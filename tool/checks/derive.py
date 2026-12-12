"""Development diagnostics, never called by the assembler.

Make reproducible overlapping windows from the supplied mini references.
Use a new directory for the generated FASTQ and manifest files.
"""
from pathlib import Path
from random import Random
import sys
import numpy as np


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def references(directory):
    for path in sorted(directory.glob("*.fna")):
        for item in path.read_text().split(">")[1:]:
            yield "".join(item.splitlines()[1:]).upper()


def manifest(out, key, tech, files):
    (out / (key + ".tsv")).write_text(
        f"sample\ttech\tfiles\n{key}\t{tech}\t{files}\n"
    )


def paired(out, refs):
    rng = Random(22)
    num = 0
    with (out/"paired1.fq").open("w") as a, (out/"paired2.fq").open("w") as b:
        for seq in references(refs):
            n = len(seq)
            for _ in range(round(n/15)):
                length = rng.randrange(315, 455)
                start = rng.randrange(n-length+1)
                r1 = seq[start:start+150]
                r2 = rc(seq[start+length-150:start+length])
                if rng.randrange(2):
                    r1, r2 = r2, r1
                for f, s in ((a, r1), (b, r2)):
                    f.write(f'@p{num}\n{s}\n+\n{"I"*150}\n')
                num += 1
    manifest(out, "paired", "illumina", "paired1.fq,paired2.fq")
    for mate in (1, 2):
        with (out/f"paired{mate}.fq").open("rb") as f, (out/f"sparse{mate}.fq").open("wb") as g:
            for j, line in enumerate(f):
                if j % 20 < 8:
                    g.write(line)
    manifest(out, "sparse", "illumina", "sparse1.fq,sparse2.fq")


def windows(out, refs):
    rng = Random(8)
    segments = []
    for seq in references(refs):
        n = len(seq)
        for _ in range(max(1, round(n/1500))):
            length = min(n, rng.randrange(9500, 20501))
            start = rng.randrange(n-length+1)
            s = seq[start:start+length]
            segments.append(rc(s) if rng.randrange(2) else s)
    rng.shuffle(segments)
    with (out/"windows.fq").open("w") as f:
        for j, s in enumerate(segments):
            f.write(f'@w{j}\n{s}\n+\n{"I"*len(s)}\n')
    for tech in ("hifi", "ont"):
        manifest(out, tech, tech, "windows.fq")


def stress(out, rng, key, tech, p, q, duplicate=False):
    # These operations perturb input windows only. No reference bases or
    # positions are saved in the program or passed to the assembler.
    with (out/"windows.fq").open("rb") as f, (out/(key+".fq")).open("wb") as g:
        for header in f:
            bases = np.frombuffer(f.readline().rstrip(), dtype="u1")
            f.readline()
            f.readline()
            x = rng.random(len(bases))
            if duplicate:
                s = bases.repeat((x >= p).astype(int) + (x > 1-p)).tobytes()
            else:
                s = bases[x >= p].tobytes()
            g.write(header + s + b"\n+\n" + q*len(s) + b"\n")
    manifest(out, key, tech, key+".fq")


if __name__ == "__main__":
    mini, out = map(Path, sys.argv[1:])
    out.mkdir()
    paired(out, mini/"refs")
    windows(out, mini/"refs")
    rng = np.random.default_rng(55)
    stress(out, rng, "thin_hifi", "hifi", .004, b"I")
    stress(out, rng, "thin_ont", "ont", .04, b"I")
    stress(out, np.random.default_rng(55), "strong_ont", "ont", .08, b"-")
    stress(out, np.random.default_rng(51), "balanced", "ont", .035, b"-", True)
    lines = (mini/"manifest.tsv").read_text().strip().splitlines()
    with (out/"combined.tsv").open("w") as f:
        print(lines[0], file=f)
        for line in lines[1:]:
            name, tech, files = line.split("\t")
            paths = ",".join(str((mini/p).resolve()) for p in files.split(","))
            print(name, tech, paths, sep="\t", file=f)
        print("windows\tillumina\tpaired1.fq,paired2.fq", file=f)
