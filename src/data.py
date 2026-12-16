"""Download TCGA-OV (PanCancer Atlas) from cBioPortal and build one aligned table per data layer."""
from pathlib import Path
import json
import urllib.request
import numpy as np
import pandas as pd

RAW = Path(__file__).resolve().parents[1] / "data" / "raw" / "tcga_ov"
STUDY = "ov_tcga_pan_can_atlas_2018"
HUB = f"https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/{STUDY}/"
FILES = {f: HUB + f for f in ["data_mutations.txt", "data_cna.txt", "data_mrna_seq_v2_rsem.txt", "data_rppa.txt"]}
# These two are served from other endpoints (not stored in Git LFS / LFS copy unavailable).
FILES["data_clinical_sample.txt"] = HUB.replace("media.githubusercontent.com/media", "raw.githubusercontent.com") + "data_clinical_sample.txt"
FILES["clinical_patient.json"] = (f"https://www.cbioportal.org/api/studies/{STUDY}/clinical-data"
                                  "?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=1000000")
LAYERS = ["clinical", "mutation", "cna", "rna", "protein"]
SILENT = {"Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "RNA", "IGR"}
# Genes fixed in advance from the HGSOC literature (TCGA 2011 and later), not chosen by their association here.
MUT_GENES = ["TP53", "BRCA1", "BRCA2", "NF1", "RB1", "CDK12", "CSMD3"]
CNA_GENES = ["CCNE1", "MYC", "MECOM", "KRAS", "AKT2", "PTEN", "RB1", "NF1"]


def download():
    RAW.mkdir(parents=True, exist_ok=True)
    for name, url in FILES.items():
        if not (RAW / name).exists():
            print("downloading", name)
            urllib.request.urlretrieve(url, RAW / name)


def _matrix(name, id_cols):
    d = pd.read_csv(RAW / name, sep="\t", low_memory=False)
    gene = d[id_cols[0]]
    d = d.drop(columns=id_cols)
    d = d.loc[:, d.columns.str.endswith("-01")]  # primary tumours only
    d.columns = d.columns.str[:12]
    d.index = gene
    return d[d.index.notna()].T


def load():
    """Return (clinical dataframe with outcome, {layer: features}); a layer holds only patients measured in it."""
    c = pd.DataFrame(json.loads((RAW / "clinical_patient.json").read_text(encoding="utf8")))
    c = c.pivot(index="patientId", columns="clinicalAttributeId", values="value")
    s = pd.read_csv(RAW / "data_clinical_sample.txt", sep="\t", comment="#")
    s = s[s.SAMPLE_TYPE == "Primary"].set_index("PATIENT_ID")
    c = c.join(s[["GRADE", "ANEUPLOIDY_SCORE", "TISSUE_SOURCE_SITE"]], how="inner")
    c["time"] = pd.to_numeric(c.OS_MONTHS)
    c["event"] = c.OS_STATUS.str[0].astype(float)
    c["age"] = pd.to_numeric(c.AGE)
    c = c[c.time.gt(0) & c.event.notna()].sort_index()

    L = {}
    g = c.GRADE.map({"G1": 0, "G2": 0, "G3": 1})
    L["clinical"] = pd.DataFrame({"age": c.age, "grade3": g})[c.age.notna()]

    m = pd.read_csv(RAW / "data_mutations.txt", sep="\t", comment="#", low_memory=False,
                    usecols=["Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification"])
    m["p"] = m.Tumor_Sample_Barcode.str[:12]
    prof = sorted(set(m.p))  # no call of any kind is treated as "not measured", not as "no mutation"
    ns = m[~m.Variant_Classification.isin(SILENT)]
    mut = pd.DataFrame({k: pd.Series(1.0, index=ns.p[ns.Hugo_Symbol == k].unique()) for k in MUT_GENES}).reindex(prof).fillna(0)
    mut["log_burden"] = np.log1p(ns.groupby("p").size().reindex(prof).fillna(0))
    L["mutation"] = mut

    cna = _matrix("data_cna.txt", ["Hugo_Symbol", "Entrez_Gene_Id"])
    cna = cna.apply(pd.to_numeric, errors="coerce")
    f = cna.loc[:, ~cna.columns.duplicated()][CNA_GENES].copy()
    f["altered_fraction"] = (cna != 0).mean(axis=1)
    f["aneuploidy"] = c.ANEUPLOIDY_SCORE.reindex(f.index)
    L["cna"] = f

    r = _matrix("data_mrna_seq_v2_rsem.txt", ["Hugo_Symbol", "Entrez_Gene_Id"]).apply(pd.to_numeric, errors="coerce")
    r = r.loc[:, r.notna().all() & ~r.columns.duplicated()]
    L["rna"] = np.log2(r.clip(lower=0) + 1)

    p = _matrix("data_rppa.txt", ["Composite.Element.REF"]).apply(pd.to_numeric, errors="coerce")
    p.columns = [x.split("|")[1] for x in p.columns]
    L["protein"] = p.loc[:, p.notna().mean() > 0.8]
    return c, {k: v.loc[v.index.intersection(c.index)].sort_index() for k, v in L.items()}
