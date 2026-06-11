#!/usr/bin/env python3
import argparse
from pyfaidx import Fasta


def main():
    parser = argparse.ArgumentParser(description="List FASTA record names and lengths.")
    parser.add_argument("--genome", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    fasta = Fasta(args.genome)
    with open(args.out, "w") as f:
        f.write("record\tlength\n")
        for name in fasta.keys():
            f.write(f"{name}\t{len(fasta[name])}\n")

    print(f"Saved FASTA record list to {args.out}")


if __name__ == "__main__":
    main()
