"""Identify the markers Kover selected and decide whether each is a known determinant of its cohort's resistance.

Inputs: handover/outgoing/kover_marker_annotation/selected_features.tsv (every Kover-selected feature);
data/external/marker_annotation_out/<species>/ (server extraction: feature maps, PanTA annotation and sequences);
data/external/references/<species>/ (variant-calling reference FASTA + NCBI GFF3, scripts/25);
AMRFinderPlus 4.2.7, database 2026-08-07.1 (conda env amr_annot).

Identity of each feature
  gene_pa  G pattern -> PanTA gene families -> family protein -> AMRFinderPlus (-p); plus PanTA family/gene names
  gene_cn  CL cluster -> representative gene -> protein -> AMRFinderPlus (-p); plus PanTA gene name
  unitigs  P pattern -> unitig sequences -> BLASTn vs AMRFinderPlus AMR_CDS (>= 95% identity over >= 25 bp or
           >= 90% of the unitig) and vs the reference genome (same thresholds) -> overlapping or downstream gene (GFF3)
  variants contig:pos:ref>alt -> reference gene containing pos, or the gene starting <= 200 bp downstream (promoter)
Known determinant for a cohort (decided per drug, independent of the data):
  acquired element: AMRFinderPlus AMR hit whose Class matches the drug class;
  mutational gene: gene of an AMRFinderPlus point mutation (AMRProt-mutation / AMR_DNA tables) for that organism and
  drug class, any gene named in the cohort's key_resistance_mechanisms, or, for M. tuberculosis, the drug's genes in
  the WHO mutation catalogue (curated list below; verify against the catalogue before publication).
Outputs: tables/C_kover_marker_identity.tsv (one row per species x representation x feature)
         tables/C_kover_marker_known.tsv    (one row per Kover cell x fold: top rule and whether it is known)
"""
from pathlib import Path
import json
import os
import re
import subprocess
import pandas as pd
from class_map import load_class_mapping

ROOT = Path(__file__).resolve().parents[1]
ANN = ROOT / "data/external/marker_annotation_out"
REF = ROOT / "data/external/references"
REL = ROOT / "amr_benchmark_results_v2"
TMP = ROOT / "data/derived/marker_identity_work"; TMP.mkdir(parents=True, exist_ok=True)
ENV = Path(os.environ.get("AMRFINDER_BIN", Path.home() / "opt/miniconda3/envs/amr_annot/bin"))  # only used if the cache misses
DB = Path(os.environ.get("AMRFINDER_DB", Path.home() / "opt/miniconda3/share/amrfinderplus/data/2026-08-07.1"))
TAX = {"Escherichia_coli": "Escherichia", "Klebsiella_pneumoniae": "Klebsiella_pneumoniae", "Salmonella_enterica": "Salmonella",
       "Staphylococcus_aureus": "Staphylococcus_aureus", "Streptococcus_pneumoniae": "Streptococcus_pneumoniae",
       "Neisseria_gonorrhoeae": "Neisseria_gonorrhoeae", "Mycobacterium_tuberculosis": None}
CLS = {"Quinolones": {"QUINOLONE"}, "Beta-lactams": {"BETA-LACTAM"}, "Aminoglycosides": {"AMINOGLYCOSIDE"},
       "Tetracyclines": {"TETRACYCLINE"}, "Folate pathway inhibitors": {"SULFONAMIDE", "TRIMETHOPRIM"},
       "Macrolides": {"MACROLIDE"}, "Lincosamides": {"LINCOSAMIDE"}, "Phenicols": {"PHENICOL"}, "Polymyxins": {"COLISTIN"},
       "Rifamycins": {"RIFAMYCIN"}, "Fosfomycin": {"FOSFOMYCIN"}, "Nitrofurans": {"NITROFURAN"},
       "Oxazolidinones": {"OXAZOLIDINONE"}, "Fusidanes": {"FUSIDIC ACID"}, "Mupirocin": {"MUPIROCIN"}}
# M. tuberculosis: genes of the WHO catalogue of mutations (2nd edition, 2023) per drug. VERIFY before publication.
TB = {"rifampicin": "rpoB", "rifabutin": "rpoB", "isoniazid": "katG inhA fabG1 ahpC", "ethambutol": "embB embA embC",
      "pyrazinamide": "pncA", "streptomycin": "rpsL rrs gid", "amikacin": "rrs eis", "kanamycin": "rrs eis",
      "capreomycin": "rrs tlyA", "ethionamide": "ethA inhA fabG1", "prothionamide": "ethA inhA fabG1",
      "ofloxacin": "gyrA gyrB", "levofloxacin": "gyrA gyrB", "moxifloxacin": "gyrA gyrB", "ciprofloxacin": "gyrA gyrB",
      "fluoroquinolones": "gyrA gyrB", "bedaquiline": "Rv0678 mmpR5 pepQ atpE", "clofazimine": "Rv0678 mmpR5 pepQ",
      "linezolid": "rplC rrl", "delamanid": "ddn fgd1 fbiA fbiB fbiC", "pretomanid": "ddn fgd1 fbiA fbiB fbiC",
      "cycloserine": "ald alr", "p-aminosalicylic_acid": "thyA folC ribD"}
MATCH = {"acquired": {"gene_pa", "gene_cn", "unitigs"}, "mutational": {"variants", "unitigs"}, "mixed": {"unitigs"}}


def read_fasta(p):
    seqs, name = {}, None
    for l in open(p):
        if l.startswith(">"):
            name = l[1:].split()[0].rstrip(","); seqs[name] = []
        elif name:
            seqs[name].append(l.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(d, p):
    with open(p, "w") as f:
        for k, v in d.items():
            f.write(f">{k}\n{v}\n")


FAILED_PROTEINS = []


def _amrfinder_batch(items, path):
    """Run AMRFinderPlus on a list of (id, seq); on an internal error split the batch to isolate the protein."""
    fa = path.with_suffix(".faa"); write_fasta(dict(items), fa)
    p = subprocess.run([str(ENV / "amrfinder"), "-p", str(fa), "-o", str(path), "--threads", "4", "-d", str(DB)],
                       capture_output=True)
    if p.returncode == 0:
        return [pd.read_csv(path, sep="\t")]
    if len(items) == 1:
        FAILED_PROTEINS.append(items[0][0]); return []
    h = len(items) // 2
    return (_amrfinder_batch(items[:h], path.with_name(path.stem + "a.tsv")) +
            _amrfinder_batch(items[h:], path.with_name(path.stem + "b.tsv")))


def amrfinder_proteins(prot, tag):
    out = TMP / f"{tag}.amrfinder.tsv"
    if out.exists():
        r = pd.read_csv(out, sep="\t")
    else:
        items = [(re.sub(r"[^A-Za-z0-9_.:-]", "_", k), v.rstrip("*")) for k, v in prot.items() if v]
        parts = _amrfinder_batch(items, TMP / f"{tag}.part.tsv")
        r = pd.concat(parts) if parts else pd.DataFrame(columns=["Protein id", "Element symbol", "Class", "Type"])
        r.to_csv(out, sep="\t", index=False)
        for f in TMP.glob(f"{tag}.part*"):
            f.unlink()
    r = r[r["Type"] == "AMR"] if "Type" in r else r[r["Element type"] == "AMR"]
    pid = "Protein id" if "Protein id" in r else "Protein identifier"
    sym = "Element symbol" if "Element symbol" in r else "Gene symbol"
    return {k: list(zip(g[sym], g["Class"])) for k, g in r.groupby(pid)}


def blast(query, db_fa, tag):
    out = TMP / f"{tag}.blast.tsv"
    if not out.exists():
        if not Path(str(db_fa) + ".nin").exists() and not Path(str(db_fa) + ".ndb").exists():
            subprocess.run([str(ENV / "makeblastdb"), "-in", str(db_fa), "-dbtype", "nucl"], check=True, capture_output=True)
        subprocess.run([str(ENV / "blastn"), "-query", str(query), "-db", str(db_fa), "-outfmt",
                        "6 qseqid sseqid pident length qlen sstart send", "-perc_identity", "95", "-max_target_seqs", "5",
                        "-word_size", "11", "-num_threads", "4", "-out", str(out)], check=True, capture_output=True)
    b = pd.read_csv(out, sep="\t", names=["q", "s", "pid", "len", "qlen", "ss", "se"])
    # unitigs are short (median ~34 bp) and often run past the edge of a gene: keep >= 25 bp aligned at >= 95%
    # identity (chance matches of that length are negligible), or >= 90% of the unitig if it is shorter
    return b[b.len >= (0.9 * b.qlen).clip(upper=25)]


# Some references (N. gonorrhoeae MTGL01, S. pneumoniae LN831051) name most genes only by locus tag; take the
# resistance-relevant gene symbol from the protein product instead, and harmonise a few symbol spellings.
PRODUCT_SYMBOL = [(r"^DNA gyrase subunit A", "gyrA"), (r"^DNA gyrase subunit B", "gyrB"),
                  (r"^DNA topoisomerase (IV|4) subunit A", "parC"), (r"^DNA topoisomerase (IV|4) subunit B", "parE"),
                  (r"RNA polymerase subunit beta$", "rpoB"), (r"^catalase[- ]peroxidase", "katG"),
                  (r"^30S ribosomal protein S10$", "rpsJ"), (r"^30S ribosomal protein S12$", "rpsL"),
                  (r"^50S ribosomal protein L4$", "rplD"), (r"^50S ribosomal protein L22$", "rplV"),
                  (r"^16S ribosomal RNA", "rrs"), (r"^23S ribosomal RNA", "rrl"), (r"^dihydropteroate synthase", "folP"),
                  (r"^penicillin-binding protein 2X", "pbp2x"), (r"^penicillin-binding protein 2B", "pbp2b"),
                  (r"^penicillin-binding protein 1A", "pbp1a")]
SYNONYM = {"pbpx": "pbp2x", "pbp2x": "pbp2x", "pbp2b": "pbp2b", "pbp1a": "pbp1a", "pona": "pbp1a"}


def load_genes(sp):
    prod = {}
    for l in open(REF / sp / "reference.gff3"):
        f = l.rstrip("\n").split("\t")
        if len(f) >= 9 and f[2] in ("CDS", "rRNA"):
            a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            if a.get("locus_tag") and a.get("product"):
                prod[a["locus_tag"]] = a["product"].replace("%2C", ",")
    rows = []
    for l in open(REF / sp / "reference.gff3"):
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("gene", "pseudogene"):
            continue
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        names = {a.get("gene"), a.get("Name"), a.get("locus_tag"), a.get("old_locus_tag")} - {None}
        pr = prod.get(a.get("locus_tag"), "")
        names |= {sym for rx, sym in PRODUCT_SYMBOL if re.search(rx, pr, re.I)}
        if sp == "Neisseria_gonorrhoeae":
            names |= {"penA"} if re.fullmatch(r"penicillin-binding protein 2", pr, re.I) else set()
            names |= {"mtrR"} if re.search(r"MtrR|multiple transferable resistance", pr) else set()
        names |= {SYNONYM[n.lower()] for n in list(names) if n.lower() in SYNONYM}
        rows.append((f[0], int(f[3]), int(f[4]), f[6], names))
    return pd.DataFrame(rows, columns=["seq", "start", "end", "strand", "names"])


def genes_at(genes, seq, pos, up=200):
    """Names of genes containing pos, else of genes starting <= up bp downstream of pos (promoter)."""
    g = genes[genes.seq == seq]
    hit = g[(g.start <= pos) & (g.end >= pos)]
    if len(hit):
        return set().union(*hit.names), "in_gene"
    prom = g[((g.strand == "+") & (g.start > pos) & (g.start - pos <= up)) | ((g.strand == "-") & (g.end < pos) & (pos - g.end <= up))]
    return (set().union(*prom.names), "promoter") if len(prom) else (set(), "intergenic")


# ---- known determinant sets per cohort ----------------------------------------------------------------------------
cov = pd.read_csv(ROOT / "data/derived/cohort_covariates.tsv", sep="\t")[["species", "antibiotic", "drug_class_broad", "mechanism"]]
cm = load_class_mapping().assign(species=lambda d: d.species.str.replace(" ", "_"))
norm = lambda s: s.str.lower().str.replace(r"[^a-z0-9]", "", regex=True)
cov = cov.assign(k=norm(cov.antibiotic)).merge(cm.assign(k=norm(cm.antibiotic))[["species", "k", "key_resistance_mechanisms"]],
                                               on=["species", "k"], how="left").drop(columns="k")
mut = pd.read_csv(DB / "AMRProt-mutation.tsv", sep="\t")
mut["gene"] = mut.standard_mutation_symbol.str.split("_").str[0]
dna = []
for f in DB.glob("AMR_DNA-*.tsv"):
    t = pd.read_csv(f, sep="\t"); t["taxgroup"] = f.stem.replace("AMR_DNA-", ""); dna.append(t)
dna = pd.concat(dna)
dna["gene"] = dna.standard_mutation_symbol.astype(str).str.split("_").str[0]
RRNA = {"16s": {"rrs", "rrsa", "rrsb", "rrsc", "rrsd", "rrse", "rrsg", "rrsh"}, "23s": {"rrl", "rrla", "rrlb", "rrlc", "rrld", "rrle", "rrlg", "rrlh"}}
fam = pd.read_csv(DB / "fam.tsv", sep="\t", dtype=str).rename(columns={"#node_id": "node"}).set_index("node")


SYMN = lambda x: re.sub(r"[^a-z0-9]", "", str(x).lower())
SYM2CLS = {SYMN(r.gene_symbol): r["class"] for _, r in fam.reset_index().iterrows()
           if r.get("type") == "AMR" and isinstance(r["class"], str) and r["class"] and r.gene_symbol not in ("-", "")}


def name_hits(names):
    """AMR elements recognised from gene names alone (fallback when AMRFinderPlus cannot process a protein)."""
    out = set()
    for n in names:
        k = SYMN(re.sub(r"_\d+$", "", str(n)))
        if k in SYM2CLS and len(k) >= 3:
            out.add((n, SYM2CLS[k]))
    return out


def node_class(node):
    """Drug class of an AMRFinderPlus family node, walking up the hierarchy (alleles inherit from families)."""
    seen = 0
    while isinstance(node, str) and node and seen < 20:
        if node in fam.index and isinstance(fam.loc[node, "class"], str) and fam.loc[node, "class"]:
            return fam.loc[node, "class"]
        node = fam.loc[node, "parent_node_id"] if node in fam.index else re.sub(r"[-_.]?\d+$", "", node) if re.search(r"\d$", node) else None
        seen += 1
    return ""


def known_sets(r):
    cls = CLS.get(r.drug_class_broad, set())
    genes = set()
    if TAX[r.species]:
        m = mut[(mut["#taxgroup"] == TAX[r.species])]
        genes |= set(m[m["class"].astype(str).str.split("/").map(lambda x: bool(cls & set(x)))].gene)
        dd = dna[dna.taxgroup == TAX[r.species]]
        if "class" in dd:
            genes |= set(dd[dd["class"].astype(str).str.split("/").map(lambda x: bool(cls & set(x)))].gene)
    else:
        genes |= set(TB.get(r.antibiotic, "").split())
    genes |= {t for t in re.split(r"[^A-Za-z0-9]+", str(r.key_resistance_mechanisms)) if re.fullmatch(r"[a-z]{3,4}[A-Z][A-Za-z0-9]*|Rv\d{4}c?", t)}
    genes = {g.lower() for g in genes}
    genes |= {SYNONYM[g] for g in list(genes) if g in SYNONYM}
    if re.search(r"pbp", str(r.key_resistance_mechanisms), re.I):          # "pbp1a/2b/2x" -> all three PBP genes
        genes |= {"pbp1a", "pbp2b", "pbp2x"}
    for k, v in RRNA.items():
        if k in genes:
            genes |= v
    return cls, genes


cov["known_cls"], cov["known_genes"] = zip(*cov.apply(known_sets, axis=1))

# ---- identity of every selected feature ----------------------------------------------------------------------------
sel = pd.read_csv(ROOT / "handover/outgoing/kover_marker_annotation/selected_features.tsv", sep="\t")
ident = []
for sp, s in sel.groupby("species"):
    a = ANN / sp; genes = load_genes(sp); ref = REF / sp / "reference.fasta"
    # gene_pa
    pa = pd.read_csv(a / "gene_pa_selected_map.tsv", sep="\t")
    fam_prot = read_fasta(a / "selected_representative_clusters_prot.fasta")
    hits_pa = amrfinder_proteins(fam_prot, f"{sp}_gene_pa")
    for g, fams in pa.groupby("pattern_id").gene_id:
        fams = list(fams); key = [re.sub(r"[^A-Za-z0-9_.:-]", "_", f) for f in fams]
        amr = sorted({x for k in key for x in hits_pa.get(k, [])} | name_hits(fams))
        ident.append(dict(species=sp, rep="gene_pa", feature=g, names=";".join(fams[:20]), n_members=len(fams),
                          amr=";".join(f"{e}|{c}" for e, c in amr), placement="pangenome"))
    # gene_cn
    cn = pd.read_csv(a / "gene_cn_selected_map.tsv", sep="\t", usecols=[0, 1])
    reps = set(cn.representative_gene)
    ga = pd.concat(c[c.gene_id.isin(reps)] for c in pd.read_csv(a / "gene_annotation_selected.csv", chunksize=500000,
                                                                  usecols=["gene_id", "gene_name", "gene_product"]))
    gname = ga.drop_duplicates("gene_id").set_index("gene_id")
    rep_prot = {k: v for k, v in read_fasta(a / "selected_representative.fasta").items() if k in reps}
    hits_cn = amrfinder_proteins(rep_prot, f"{sp}_gene_cn")
    for r in cn.itertuples():
        k = re.sub(r"[^A-Za-z0-9_.:-]", "_", r.representative_gene)
        nm = gname.gene_name.get(r.representative_gene, ""); pr = gname.gene_product.get(r.representative_gene, "")
        hc = set(hits_cn.get(k, [])) | (name_hits([nm]) if pd.notna(nm) and nm else set())
        ident.append(dict(species=sp, rep="gene_cn", feature=r.cluster_id, names=f"{nm}" if pd.notna(nm) else "",
                          product=pr, n_members=1, amr=";".join(f"{e}|{c}" for e, c in sorted(hc)), placement="pangenome"))
    # unitigs
    un = pd.read_csv(a / "unitigs_selected_map.tsv", sep="\t")
    un["uid"] = [f"{p}_{i}" for i, p in enumerate(un.pattern_id)]
    q = TMP / f"{sp}_unitigs.fna"; write_fasta(dict(zip(un.uid, un.unitig_id)), q)
    b_amr = blast(q, DB / "AMR_CDS.fa", f"{sp}_unitigs_amrcds")
    b_amr["sym"] = b_amr.s.str.split("|").str[5]
    b_amr["node"] = b_amr.s.str.split("|").str[4]
    b_amr["cls"] = [node_class(n) or node_class(sy) for n, sy in zip(b_amr.node, b_amr.sym)]
    b_ref = blast(q, ref, f"{sp}_unitigs_ref").sort_values("pid", ascending=False).drop_duplicates("q")
    uid2p = dict(zip(un.uid, un.pattern_id))
    amr_by_p, gene_by_p = {}, {}
    for r in b_amr.itertuples():
        amr_by_p.setdefault(uid2p[r.q], set()).add(f"{r.sym}|{r.cls}")
    for r in b_ref.itertuples():
        nm, how = genes_at(genes, r.s, min(r.ss, r.se) + abs(r.se - r.ss) // 2)
        gene_by_p.setdefault(uid2p[r.q], set()).update(nm)
    for p, g in un.groupby("pattern_id"):
        ident.append(dict(species=sp, rep="unitigs", feature=p, n_members=len(g), names=";".join(sorted(gene_by_p.get(p, set()))),
                          amr=";".join(sorted(amr_by_p.get(p, set()))), placement="reference" if p in gene_by_p else "unplaced"))
    # variants
    refseq = read_fasta(ref)
    for f in s[s.representation == "variants"].feature:
        m = re.match(r"(.+):(\d+):([ACGTN]+)>([ACGTN]+)", f)
        if not m:
            ident.append(dict(species=sp, rep="variants", feature=f, placement="unparsed")); continue
        seq, pos, refb = m.group(1), int(m.group(2)), m.group(3)
        ok = refseq.get(seq, "")[pos - 1:pos - 1 + len(refb)].upper() == refb
        nm, how = genes_at(genes, seq, pos)
        ident.append(dict(species=sp, rep="variants", feature=f, names=";".join(sorted(nm)), placement=how, ref_base_ok=ok, n_members=1))
idf = pd.DataFrame(ident)
idf.to_csv(ROOT / "tables/C_kover_marker_identity.tsv", sep="\t", index=False)

# ---- top rule per Kover fold: known determinant? ---------------------------------------------------------------------
man = pd.read_csv(REL / "MANIFEST_completeness.tsv", sep="\t")
for c in man.select_dtypes(["object", "string"]):
    man[c] = man[c].str.replace(r"\s+", "", regex=True)
man = man[(man.model == "kover_cv") & (man.status == "OK")].merge(cov, on=["species", "antibiotic"])
I = idf.set_index(["species", "rep", "feature"])
out = []
for r in man.itertuples():
    d = REL / "results" / r.species / r.antibiotic / r.representation / r.model / r.cv_strategy / r.run_id
    for k in range(int(r.observed_folds)):
        f = d / f"kover_rules_fold{k}.json"
        rules = json.load(open(f))["rules"] if f.exists() else []
        if not rules:
            out.append(dict(species=r.species, antibiotic=r.antibiotic, rep=r.representation, cv=r.cv_strategy, fold=k, top=None, category="no rule")); continue
        def classify(feat):
            row = I.loc[(r.species, r.representation, feat)] if (r.species, r.representation, feat) in I.index else None
            amr = [] if row is None or pd.isna(row.get("amr")) or not row.get("amr") else [x for x in str(row["amr"]).split(";") if x]
            names = set() if row is None or pd.isna(row.get("names")) else {x.lower() for x in str(row["names"]).split(";") if x}
            amr_cls = {c for x in amr if "|" in x for c in x.split("|")[1].split("/")}
            known = bool(amr_cls & r.known_cls) or any(x.split("|")[0].lower() in r.known_genes for x in amr) or bool(names & r.known_genes)
            cat = ("known determinant" if known else "AMR gene, other drug class" if amr else
                   "unplaced" if row is not None and row.get("placement") == "unplaced" else "other gene / locus")
            return cat, amr, names
        ranked = sorted(rules, key=lambda x: -x["importance"])
        top = ranked[0]["feature"]
        cat, amr, names = classify(top)
        cats_all = [classify(x["feature"])[0] for x in ranked]
        first_known = next((i + 1 for i, c in enumerate(cats_all) if c == "known determinant"), None)
        out.append(dict(species=r.species, antibiotic=r.antibiotic, rep=r.representation, cv=r.cv_strategy, fold=k, top=top,
                        mechanism=r.mechanism, drug_class_broad=r.drug_class_broad, names=";".join(sorted(names))[:200],
                        amr=";".join(amr), category=cat, match=r.representation in MATCH[r.mechanism],
                        n_rules=len(ranked), any_known=first_known is not None, first_known_rank=first_known))
res = pd.DataFrame(out)
res.to_csv(ROOT / "tables/C_kover_marker_known.tsv", sep="\t", index=False)
la = res[(res.cv == "lineage_aware") & res.top.notna()]
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 20)
print(pd.crosstab([la.mechanism, la.rep], la.category, normalize="index").round(2))
print(pd.crosstab([la.mechanism, la.rep], la.category).sum(axis=1).rename("folds").to_string())
print("\nproteins AMRFinderPlus could not process (left unannotated):", FAILED_PROTEINS)
print("\nmatched vs mismatched, share known determinant:", la.groupby("match").category.apply(lambda c: (c == "known determinant").mean()).round(3).to_dict())
print("matched vs mismatched, known determinant anywhere in the rule set:", la.groupby("match").any_known.mean().round(3).to_dict())
print(la.groupby(["mechanism", "rep"]).agg(top=("category", lambda c: (c == "known determinant").mean()), anywhere=("any_known", "mean")).round(2))
