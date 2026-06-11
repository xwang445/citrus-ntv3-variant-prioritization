#!/usr/bin/env python3
import argparse
import re
import numpy as np
import pandas as pd
import jax.numpy as jnp
from tqdm import tqdm
from pyfaidx import Fasta
from nucleotide_transformer_v3.pretrained import get_pretrained_ntv3_model


def sanitize_sequence(seq):
    return re.sub("[^ACGT]", "N", seq.upper())


def build_ref_alt_sequences(fasta, chrom, pos, ref, alt, flank):
    pos = int(pos)
    start = pos - flank - 1
    end = pos + flank
    if start < 0:
        raise ValueError(f"SNP too close to chromosome start: {chrom}:{pos}")
    seq = sanitize_sequence(fasta[chrom][start:end].seq)
    expected_len = 2 * flank + 1
    if len(seq) != expected_len:
        raise ValueError(f"Unexpected sequence length for {chrom}:{pos}. Expected {expected_len}, got {len(seq)}.")
    center = flank
    genome_base = seq[center]
    ref = str(ref).upper()
    alt = str(alt).upper()
    if ref not in ["A", "C", "G", "T"]:
        raise ValueError(f"Invalid REF allele: {ref}")
    if alt not in ["A", "C", "G", "T"]:
        raise ValueError(f"Invalid ALT allele: {alt}")
    ref_match = genome_base == ref
    ref_seq = seq[:center] + ref + seq[center + 1:]
    alt_seq = seq[:center] + alt + seq[center + 1:]
    if len(ref_seq) % 128 != 0:
        trim = len(ref_seq) % 128
        ref_seq = ref_seq[:-trim]
        alt_seq = alt_seq[:-trim]
    return ref_seq, alt_seq, genome_base, ref_match


def mean_embedding(model, tokenizer, sequences):
    tokens = tokenizer.batch_np_tokenize(sequences)
    outputs = model(tokens)
    emb = outputs["embedding"]
    padding_mask = jnp.expand_dims(tokens != tokenizer.pad_token_id, axis=-1)
    masked_emb = emb * padding_mask
    seq_lengths = jnp.sum(padding_mask, axis=1)
    mean_emb = jnp.sum(masked_emb, axis=1) / seq_lengths
    return np.array(mean_emb)


def main():
    parser = argparse.ArgumentParser(description="Run NTv3 REF-vs-ALT embedding scoring for citrus GWAS SNPs.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--flank", type=int, default=2048)
    parser.add_argument("--max-snps", type=int, default=None)
    args = parser.parse_args()

    df = pd.read_csv(args.input, sep="\t")
    required_cols = ["Trait", "SNP", "FASTA_Chromosome", "Position", "REF", "ALT"]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    df["REF"] = df["REF"].astype(str).str.upper()
    df["ALT"] = df["ALT"].astype(str).str.upper()
    df["FASTA_Chromosome"] = df["FASTA_Chromosome"].astype(str)
    valid = df["REF"].isin(["A", "C", "G", "T"]) & df["ALT"].isin(["A", "C", "G", "T"]) & df["FASTA_Chromosome"].ne("") & df["FASTA_Chromosome"].ne("nan")
    skipped = len(df) - int(valid.sum())
    df = df.loc[valid].copy()
    if args.max_snps is not None:
        df = df.head(args.max_snps)

    print(f"Valid SNPs with REF/ALT for scoring: {len(df)}")
    print(f"Skipped SNPs missing REF/ALT/chromosome: {skipped}")
    if len(df) == 0:
        pd.DataFrame().to_csv(args.out, sep="\t", index=False)
        return

    fasta = Fasta(args.genome)
    print("Loading NTv3 pretrained model...")
    model, tokenizer, config = get_pretrained_ntv3_model(model_name="NTv3_100M_pre", embeddings_layers_to_save=(6,), use_bfloat16=True)

    results = []
    for _, row in tqdm(df.iterrows(), total=len(df)):
        out = row.to_dict()
        try:
            ref_seq, alt_seq, genome_base, ref_match = build_ref_alt_sequences(fasta, row["FASTA_Chromosome"], row["Position"], row["REF"], row["ALT"], args.flank)
            emb = mean_embedding(model, tokenizer, [ref_seq, alt_seq])
            emb_ref = emb[0]
            emb_alt = emb[1]
            euclidean = float(np.linalg.norm(emb_ref - emb_alt))
            cosine = float(np.dot(emb_ref, emb_alt) / (np.linalg.norm(emb_ref) * np.linalg.norm(emb_alt)))
            out.update({
                "Genome_Base": genome_base,
                "REF_matches_genome": ref_match,
                "NTv3_Model": "NTv3_100M_pre",
                "NTv3_Flank_bp": args.flank,
                "NTv3_Sequence_Length": len(ref_seq),
                "NTv3_Embedding_Dim": emb_ref.shape[0],
                "NTv3_REF_ALT_Euclidean": euclidean,
                "NTv3_REF_ALT_Cosine": cosine,
                "NTv3_Status": "success",
            })
        except Exception as e:
            out.update({
                "Genome_Base": "",
                "REF_matches_genome": "",
                "NTv3_Model": "NTv3_100M_pre",
                "NTv3_Flank_bp": args.flank,
                "NTv3_Sequence_Length": "",
                "NTv3_Embedding_Dim": "",
                "NTv3_REF_ALT_Euclidean": np.nan,
                "NTv3_REF_ALT_Cosine": np.nan,
                "NTv3_Status": f"failed: {e}",
            })
        results.append(out)

    res = pd.DataFrame(results)
    res = res.sort_values("NTv3_REF_ALT_Euclidean", ascending=False, na_position="last")
    res.to_csv(args.out, sep="\t", index=False)
    print("Saved output:", args.out)
    show_cols = ["Trait", "SNP", "Chromosome", "Position", "REF", "ALT", "NTv3_REF_ALT_Euclidean", "NTv3_Status"]
    print(res[[c for c in show_cols if c in res.columns]].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
