#!/usr/bin/env python3
import argparse
import sys
import pandas as pd
from pyfaidx import Fasta

VALID_BASES = {"A", "C", "G", "T"}


def find_col(columns, candidates):
    for c in candidates:
        if c in columns:
            return c
    lower_map = {c.lower(): c for c in columns}
    for c in candidates:
        if c.lower() in lower_map:
            return lower_map[c.lower()]
    return None


def parse_hapmap_alleles(x):
    if pd.isna(x):
        return []
    s = str(x).strip().upper().replace("|", "/").replace(":", "/").replace(",", "/")
    alleles = []
    for a in s.split("/"):
        a = a.strip()
        if a in VALID_BASES and a not in alleles:
            alleles.append(a)
    return alleles


def normalize_chrom_value(x):
    s = str(x).strip()
    if s.endswith(".0"):
        s = s[:-2]
    for prefix in ["chromosome", "Chromosome", "CHR", "Chr", "chr"]:
        if s.startswith(prefix):
            s = s[len(prefix):]
    return s


def find_chrom_name(fasta, chrom):
    chrom_norm = normalize_chrom_value(chrom)
    candidates = [
        chrom_norm,
        f"chr{chrom_norm}",
        f"Chr{chrom_norm}",
        f"CHR{chrom_norm}",
        f"chromosome{chrom_norm}",
        f"Chromosome{chrom_norm}",
        f"Cclementina_Chr{chrom_norm}",
        f"Cclementina_chr{chrom_norm}",
        f"Cclementina_v1.0_chr{chrom_norm}",
        f"Cclementina_182_v1_chr{chrom_norm}",
        f"scaffold_{chrom_norm}",
        f"scaffold{chrom_norm}",
    ]
    fasta_names = list(fasta.keys())
    fasta_set = set(fasta_names)
    for c in candidates:
        if c in fasta_set:
            return c
    for name in fasta_names:
        lname = name.lower()
        cn = chrom_norm.lower()
        if lname == cn or any(lname.endswith(suf) for suf in [f"chr{cn}", f"chromosome{cn}", f"_{cn}", f".{cn}"]):
            return name
    raise ValueError(f"Could not match chromosome {chrom} to FASTA records.")


def get_ref_base(fasta, fasta_chrom, pos):
    pos = int(pos)
    base = fasta[fasta_chrom][pos - 1].seq.upper()
    return base if base in VALID_BASES else ""


def choose_alt_from_hapmap(ref, hapmap_alleles):
    if ref not in VALID_BASES or len(hapmap_alleles) < 2:
        return ""
    candidates = [a for a in hapmap_alleles if a != ref]
    return candidates[0] if candidates else ""


def main():
    parser = argparse.ArgumentParser(description="Prepare citrus GWAS + HapMap SNPs for NTv3 scoring.")
    parser.add_argument("--gwas", required=True)
    parser.add_argument("--hapmap", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    print("Loading GWAS table...")
    gwas = pd.read_csv(args.gwas, sep="\t")
    print("GWAS columns:", list(gwas.columns))

    print("Loading HapMap file...")
    hap = pd.read_csv(args.hapmap, sep="\t", dtype=str)
    print("HapMap first columns:", list(hap.columns[:20]))

    gwas_trait_col = find_col(gwas.columns, ["Trait"])
    gwas_snp_col = find_col(gwas.columns, ["SNP", "rs#", "rs.", "rs"])
    gwas_chr_col = find_col(gwas.columns, ["Chromosome", "chrom", "chr"])
    gwas_pos_col = find_col(gwas.columns, ["Position", "pos", "bp", "BP"])
    gwas_p_col = find_col(gwas.columns, ["P_value", "p_value", "p", "P"])
    gwas_logp_col = find_col(gwas.columns, ["MinusLog10P", "minuslog10p", "-log10p"])

    required = {
        "Trait": gwas_trait_col,
        "SNP": gwas_snp_col,
        "Chromosome": gwas_chr_col,
        "Position": gwas_pos_col,
        "P_value": gwas_p_col,
        "MinusLog10P": gwas_logp_col,
    }
    missing = [k for k, v in required.items() if v is None]
    if missing:
        raise ValueError(f"Missing required GWAS columns: {missing}")

    hap_snp_col = find_col(hap.columns, ["rs#", "rs.", "rs", "SNP"])
    hap_allele_col = find_col(hap.columns, ["alleles", "Alleles"])
    hap_chr_col = find_col(hap.columns, ["chrom", "Chromosome", "chr"])
    hap_pos_col = find_col(hap.columns, ["pos", "Position", "bp"])

    if hap_snp_col is None:
        raise ValueError("Could not find HapMap SNP column. Expected rs#, rs., or rs.")
    if hap_allele_col is None:
        raise ValueError("Could not find HapMap allele column. Expected alleles.")

    print("Using HapMap SNP column:", hap_snp_col)
    print("Using HapMap allele column:", hap_allele_col)

    fasta = Fasta(args.genome)

    keep_cols = [hap_snp_col, hap_allele_col]
    if hap_chr_col is not None:
        keep_cols.append(hap_chr_col)
    if hap_pos_col is not None:
        keep_cols.append(hap_pos_col)

    hap_small = hap[keep_cols].copy().rename(columns={hap_snp_col: "SNP", hap_allele_col: "HapMap_Alleles"})
    if hap_chr_col is not None:
        hap_small = hap_small.rename(columns={hap_chr_col: "HapMap_Chromosome"})
    if hap_pos_col is not None:
        hap_small = hap_small.rename(columns={hap_pos_col: "HapMap_Position"})
    hap_small = hap_small.drop_duplicates(subset=["SNP"], keep="first")

    gwas_small = gwas.rename(columns={
        gwas_trait_col: "Trait",
        gwas_snp_col: "SNP",
        gwas_chr_col: "Chromosome",
        gwas_pos_col: "Position",
        gwas_p_col: "P_value",
        gwas_logp_col: "MinusLog10P",
    })[["Trait", "SNP", "Chromosome", "Position", "P_value", "MinusLog10P"]].copy()

    merged = gwas_small.merge(hap_small, on="SNP", how="left")

    rows = []
    for _, row in merged.iterrows():
        hap_alleles = parse_hapmap_alleles(row.get("HapMap_Alleles", ""))
        status = "success"
        note = ""
        fasta_chrom = ""
        ref = ""
        alt = ""

        if len(hap_alleles) < 2:
            status = "invalid_or_missing_hapmap_alleles"
            note = f"Cannot parse alleles from {row.get('HapMap_Alleles', '')}"

        if status == "success":
            try:
                fasta_chrom = find_chrom_name(fasta, row["Chromosome"])
                ref = get_ref_base(fasta, fasta_chrom, row["Position"])
            except Exception as e:
                status = "reference_lookup_failed"
                note = str(e)

        if status == "success" and ref not in hap_alleles:
            status = "ref_not_in_hapmap_alleles"
            note = f"REF {ref} not in HapMap alleles {hap_alleles}"

        if status == "success":
            alt = choose_alt_from_hapmap(ref, hap_alleles)
            if alt == "":
                status = "alt_not_found"
                note = f"Cannot infer ALT from REF {ref} and alleles {hap_alleles}"

        out = {
            "Trait": row["Trait"],
            "SNP": row["SNP"],
            "Chromosome": row["Chromosome"],
            "FASTA_Chromosome": fasta_chrom,
            "Position": int(row["Position"]),
            "REF": ref,
            "ALT": alt,
            "HapMap_Alleles": row.get("HapMap_Alleles", ""),
            "Parsed_HapMap_Alleles": "/".join(hap_alleles),
            "P_value": row["P_value"],
            "MinusLog10P": row["MinusLog10P"],
            "Allele_Status": status,
            "Allele_Note": note,
        }
        if "HapMap_Chromosome" in row:
            out["HapMap_Chromosome"] = row.get("HapMap_Chromosome", "")
        if "HapMap_Position" in row:
            out["HapMap_Position"] = row.get("HapMap_Position", "")
        rows.append(out)

    out_df = pd.DataFrame(rows)
    out_df.to_csv(args.out, sep="\t", index=False)
    print("Allele preparation summary:")
    print(out_df["Allele_Status"].value_counts(dropna=False))
    print("Saved:", args.out)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"ERROR: {e}", file=sys.stderr)
        sys.exit(1)
