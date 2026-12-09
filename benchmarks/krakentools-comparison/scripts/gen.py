"""Synthetic benchmark data on top of the real NCBI taxonomy (stdlib only).

Steps (each reads what the previous ones wrote):
  db       DATA/seqid2taxid.map: the species of a mock database.
  reads    DATA/reads.kraken: paired Kraken2 output with k-mer hit lists;
           DATA/reads_R1.fq, DATA/reads_R2.fq: FASTQ of the first --fastq reads.
  samples  DATA/samples/sNNN.log: compact per-sample logs (turned into
           reports by make-kreport afterwards) and DATA/samples/sNNN.bracken.
"""

from __future__ import annotations

import argparse
import math
import os
import random

SEED = 20261209


def load_nodes(path):
    parent, rank = {}, {}
    with open(path) as handle:
        for line in handle:
            fields = line.split("\t|\t", 3)
            taxid = int(fields[0])
            parent[taxid] = int(fields[1])
            rank[taxid] = fields[2]
    return parent, rank


def load_species_names(path, wanted):
    names = {}
    with open(path) as handle:
        for line in handle:
            if not line.endswith("scientific name\t|\n"):
                continue
            fields = line.split("\t|\t", 2)
            taxid = int(fields[0])
            if taxid in wanted:
                names[taxid] = fields[1]
    return names


def lineage(taxid, parent):
    path = [taxid]
    while taxid != 1 and taxid in parent:
        taxid = parent[taxid]
        path.append(taxid)
    return path


def read_db(data):
    with open(os.path.join(data, "seqid2taxid.map")) as handle:
        return sorted({int(line.split("\t")[1]) for line in handle})


def step_db(args):
    rng = random.Random(SEED)
    parent, rank = load_nodes(os.path.join(args.taxdump, "nodes.dmp"))
    species = [taxid for taxid, value in rank.items() if value == "species"]
    chosen = rng.sample(species, args.db_species)
    with open(os.path.join(args.data, "seqid2taxid.map"), "w") as out:
        for index, taxid in enumerate(chosen):
            for copy in range(1 + (index % 3 == 0)):
                out.write(f"kraken:taxid|{taxid}|NC_{index:06d}.{copy + 1}\t{taxid}\n")
    print(f"db: {len(chosen)} species out of {len(species)}")


def community(rng, db, size):
    members = rng.sample(db, size)
    # Log-normal abundances, as in real communities.
    weights = [math.exp(rng.gauss(0, 2)) for _ in members]
    return members, weights


def hits(rng, path, others, kmers):
    """A Kraken2 hit list for one mate: runs of taxids along the lineage."""
    tokens = []
    left = kmers
    while left > 0:
        run = min(left, rng.randint(1, 30))
        roll = rng.random()
        if roll < 0.45:
            taxid = path[0]
        elif roll < 0.70:
            taxid = path[min(len(path) - 1, rng.randint(1, 6))]
        elif roll < 0.80:
            taxid = rng.choice(others)
        elif roll < 0.97:
            taxid = 0
        else:
            tokens.append(f"A:{run}")
            left -= run
            continue
        tokens.append(f"{taxid}:{run}")
        left -= run
    return " ".join(tokens)


def step_reads(args):
    rng = random.Random(SEED + 1)
    parent, _ = load_nodes(os.path.join(args.taxdump, "nodes.dmp"))
    db = read_db(args.data)
    members, weights = community(rng, db, args.community)
    paths = {taxid: lineage(taxid, parent) for taxid in members}
    kmers = args.read_len - 35 + 1
    picks = rng.choices(members, weights, k=args.reads)
    bases = "ACGT"
    kraken = open(os.path.join(args.data, "reads.kraken"), "w", buffering=1 << 20)
    r1 = open(os.path.join(args.data, "reads_R1.fq"), "w", buffering=1 << 20)
    r2 = open(os.path.join(args.data, "reads_R2.fq"), "w", buffering=1 << 20)
    quality = "I" * args.read_len
    # A pool of random sequences: building one per read would dominate.
    pool = ["".join(rng.choice(bases) for _ in range(args.read_len)) for _ in range(997)]
    length = f"{args.read_len}|{args.read_len}"
    for index, taxid in enumerate(picks):
        name = f"read_{index}"
        path = paths[taxid]
        roll = rng.random()
        if roll < 0.15:
            line = f"U\t{name}\t0\t{length}\t0:{kmers - 10} A:10 |:| 0:{kmers}\n"
        else:
            call = taxid if roll < 0.85 else path[min(len(path) - 1, rng.randint(1, 3))]
            first = hits(rng, path, members, kmers)
            second = hits(rng, path, members, kmers)
            line = f"C\t{name}\t{call}\t{length}\t{first} |:| {second}\n"
        kraken.write(line)
        if index < args.fastq:
            seq = pool[index % 997]
            r1.write(f"@{name}/1\n{seq}\n+\n{quality}\n")
            r2.write(f"@{name}/2\n{seq[::-1]}\n+\n{quality}\n")
    for handle in (kraken, r1, r2):
        handle.close()
    print(f"reads: {args.reads} reads, {args.community} species, fastq {args.fastq}")


def step_samples(args):
    rng = random.Random(SEED + 2)
    db = read_db(args.data)
    names = load_species_names(os.path.join(args.taxdump, "names.dmp"), set(db))
    base, weights = community(rng, db, args.community)
    directory = os.path.join(args.data, "samples")
    os.makedirs(directory, exist_ok=True)
    for sample in range(args.samples):
        # Each sample perturbs the shared community and adds a long tail of
        # low-abundance database species (Kraken2 false positives).
        sample_weights = [w * math.exp(rng.gauss(0, 1)) for w in weights]
        present = [(t, w) for t, w in zip(base, sample_weights) if rng.random() < 0.7]
        tail = rng.sample(db, args.tail)
        counts = {}
        classified = int(args.sample_reads * 0.85)
        main = int(classified * 0.95)
        for taxid in rng.choices([t for t, _ in present], [w for _, w in present], k=main):
            counts[taxid] = counts.get(taxid, 0) + 1
        for taxid in rng.choices(tail, k=classified - main):
            counts[taxid] = counts.get(taxid, 0) + 1
        stem = os.path.join(directory, f"s{sample:03d}")
        with open(stem + ".log", "w", buffering=1 << 20) as out:
            for index, (taxid, count) in enumerate(counts.items()):
                for read in range(count):
                    out.write(f"C\tr{index}_{read}\t{taxid}\t150\t{taxid}:116\n")
            for read in range(args.sample_reads - classified):
                out.write(f"U\tu{read}\t0\t150\t0:116\n")
        total = sum(counts.values())
        with open(stem + ".bracken", "w") as out:
            out.write(
                "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\t"
                "added_reads\tnew_est_reads\tfraction_total_reads\n"
            )
            for taxid, count in sorted(counts.items(), key=lambda item: -item[1]):
                added = count // 5
                out.write(
                    f"{names.get(taxid, f'taxon {taxid}')}\t{taxid}\tS\t{count}\t{added}\t"
                    f"{count + added}\t{(count + added) / (total * 1.2):.5f}\n"
                )
    print(f"samples: {args.samples} x {args.sample_reads} reads")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("step", choices=["db", "reads", "samples"])
    parser.add_argument("--data", required=True)
    parser.add_argument("--taxdump", required=True)
    parser.add_argument("--db-species", type=int, default=60000)
    parser.add_argument("--community", type=int, default=3000)
    parser.add_argument("--reads", type=int, default=10_000_000)
    parser.add_argument("--read-len", type=int, default=150)
    parser.add_argument("--fastq", type=int, default=1_000_000)
    parser.add_argument("--samples", type=int, default=200)
    parser.add_argument("--sample-reads", type=int, default=50_000)
    parser.add_argument("--tail", type=int, default=1500)
    args = parser.parse_args()
    {"db": step_db, "reads": step_reads, "samples": step_samples}[args.step](args)


if __name__ == "__main__":
    main()
