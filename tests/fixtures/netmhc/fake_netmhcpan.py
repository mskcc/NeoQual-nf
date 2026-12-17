#!/usr/bin/env python3
"""Deterministic stand-in for netMHCpan-4.1 (FASTA and peptide-list mode; test-only, unlicensed).

Accepts the command line the upstream NETMHCPAN4 module builds
(``-s 0 -BA 1 -f F -a A1,A2 -l 9,10 -inptype 0 -xls -xlsfile X``) and prints the real ``.output``
block layout to stdout (checked against a real netMHCpan 4.1b run in the pinned
``netmhctools:1.1.1`` image):

* a ``#`` preamble;
* per allele, in ``-a`` order: a ``<allele> : Distance to training data`` line, then per FASTA
  record (in FASTA order) the two ``# Rank Threshold`` lines, a dashed header banner, the peptide
  rows sorted by Score_EL descending, a dashed line, the ``Protein <name>. Allele <hla>. ...``
  footer and an 83-dash separator.

**Peptide-list mode** (``-p -inptype 1``, what ``modules/local/netmhc/netmhcpanpep`` runs) prints
ONE block per allele instead of one per record, with ``Pos`` 1 and ``Identity`` ``PEPLIST`` in every
row and the footer ``Protein PEPLIST. Allele <hla>. ... Number of peptides <n>``. Probed against the
real binary (docs/superpowers/notes/2026-12-16-netmhc-scatter-evidence.md, N4b Step 1): ``-l`` is
IGNORED (the line length decides, an 8-, 11- or 12-mer is scored), blank lines are skipped, a
duplicate line is scored twice, a missing trailing newline still yields the last peptide, and an
empty or blank-only list prints ``Error. No Peptide entries  read from <file>`` with no data rows
and exit 0. The fake reproduces all of that.

Row columns are those ``format_netmhcpan_output.py`` reads (Pos is 1-based, MHC printed as
``HLA-A*02:01``, Identity is the WHOLE header line with non ``[A-Za-z0-9_-]`` characters mapped to
``_`` and truncated to 15 characters, optional ``<= SB``/``<= WB`` BindLevel). As the real binary
does, non-standard residues (``X``, ``*``, U, B, Z, J, O) are printed as ``X`` and their windows are
still scored, and a record shorter than every ``-l`` length prints only a ``No peptides derived``
line (0 rows). Scores are a pure
function of (peptide, allele) (sha256), which is the property that makes chunking safe. Also writes
a tab-separated ``-xlsfile`` so the module's ``*.xls`` output exists.
"""
import argparse
import hashlib
import re
import sys

DASH = "-" * 123
SEP = "-" * 83
PEPLIST = "PEPLIST"
HDR = (" Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity"
       "  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM) BindLevel")


def parse_args(argv):
    p = argparse.ArgumentParser()
    p.add_argument("-f", dest="fasta", required=True)
    p.add_argument("-a", dest="alleles", required=True)
    p.add_argument("-l", dest="lengths", default="9,10")
    p.add_argument("-s", dest="sort", default="0")
    p.add_argument("-BA", dest="ba", default="1")
    p.add_argument("-inptype", dest="inptype", default="0")
    p.add_argument("-p", dest="peplist", action="store_true")
    p.add_argument("-xls", dest="xls", action="store_true")
    p.add_argument("-xlsfile", dest="xlsfile", default="NetMHCpan_out.xls")
    return p.parse_args(argv)


def read_fasta(path):
    recs = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = re.sub(r"[^A-Za-z0-9_-]", "_", line[1:])[:15]   # whole line
                recs.append([name, ""])
            elif line and recs:
                recs[-1][1] += line
    return recs


def read_peplist(path):
    """Peptide lines in file order; blank lines skipped, duplicates kept (what the binary does)."""
    with open(path) as fh:
        return [ln.strip() for ln in fh if ln.strip()]


def score(pep, allele):
    h = hashlib.sha256((pep + "|" + allele).encode()).hexdigest()
    return int(h[:8], 16) / 0xFFFFFFFF


def pretty(allele):
    a = allele.split("-")[-1]
    return "HLA-" + a[0] + "*" + a[1:]


def write_out(a, out, xls):
    if a.xls:
        with open(a.xlsfile, "w") as fh:
            fh.write("\n".join(xls) + "\n")
    sys.stdout.write("\n".join(out) + "\n")


def main(argv=None):
    a = parse_args(argv)
    alleles = [x for x in a.alleles.split(",") if x]
    lengths = [int(x) for x in a.lengths.split(",")]
    peplist = a.peplist or str(a.inptype) == "1"
    recs = [] if peplist else read_fasta(a.fasta)
    out = [f"# fake netMHCpan -f {a.fasta} -a {a.alleles} -l {a.lengths}",
           "# NetMHCpan version 4.1b (fake)"]
    if peplist:
        out.append("# Input is in PEPTIDE format")
    xls = ["\t".join(["Pos", "Peptide", "ID", "allele", "EL-score", "EL_Rank", "BA-score",
                      "BA_Rank", "nM"])]
    if peplist:
        peptides = read_peplist(a.fasta)
        if not peptides:
            out.append(f"Error. No Peptide entries  read from {a.fasta}")
            write_out(a, out, xls)
            return
        for allele in alleles:
            hla = pretty(allele)
            out += ["", f"{allele} : Distance to training data  0.000 "
                        f"(using nearest neighbor {allele})", "",
                    "# Rank Threshold for Strong binding peptides   0.500",
                    "# Rank Threshold for Weak binding peptides   2.000", DASH, HDR, DASH]
            n_sb = n_wb = 0
            rows = sorted(((score(pep, allele), pep) for pep in peptides),
                          key=lambda r: (-r[0], r[1]))
            for s, pep in rows:
                rank = 100 * (1 - s)
                aff = 50000 * (1 - s)
                bind = ""
                if rank < 0.5:
                    bind, n_sb = " <= SB", n_sb + 1
                elif rank < 2.0:
                    bind, n_wb = " <= WB", n_wb + 1
                out.append(f"{1:4d} {hla:>12s} {pep:>14s} {pep[:9]:>9s}  0  0  0  0  0"
                           f" {pep:>12s} {PEPLIST:>15s} {s:.7f} {rank:8.3f}"
                           f" {s:.6f} {rank:8.3f} {aff:8.2f}{bind}")
                xls.append("\t".join(["0", pep, PEPLIST, allele, f"{s:.7f}", f"{rank:.3f}",
                                      f"{s:.6f}", f"{rank:.3f}", f"{aff:.2f}"]))
            out += [DASH, "", f"Protein {PEPLIST}. Allele {hla}. Number of high binders {n_sb}."
                    f" Number of weak binders {n_wb}. Number of peptides {len(rows)}", "", SEP]
        write_out(a, out, xls)
        return
    for allele in alleles:
        hla = pretty(allele)
        out += ["", f"{allele} : Distance to training data  0.000 (using nearest neighbor {allele})",
                ""]
        for name, seq in recs:
            rows = []
            for k in lengths:
                for i in range(len(seq) - k + 1):
                    pep = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "X", seq[i:i + k])
                    rows.append((score(pep, allele), i + 1, pep))
            rows.sort(key=lambda r: (-r[0], r[1], len(r[2])))
            if not rows:
                out.append(f"No peptides derived from protein ID {name} len {len(seq)}. Skipped")
                continue
            out += ["# Rank Threshold for Strong binding peptides   0.500",
                    "# Rank Threshold for Weak binding peptides   2.000", DASH, HDR, DASH]
            n_sb = n_wb = 0
            for s, pos, pep in rows:
                rank = 100 * (1 - s)
                aff = 50000 * (1 - s)
                bind = ""
                if rank < 0.5:
                    bind, n_sb = " <= SB", n_sb + 1
                elif rank < 2.0:
                    bind, n_wb = " <= WB", n_wb + 1
                out.append(f"{pos:4d} {hla:>12s} {pep:>14s} {pep[:9]:>9s}  0  0  0  0  0"
                           f" {pep:>12s} {name:>15s} {s:.7f} {rank:8.3f}"
                           f" {s:.6f} {rank:8.3f} {aff:8.2f}{bind}")
                xls.append("\t".join([str(pos - 1), pep, name, allele, f"{s:.7f}", f"{rank:.3f}",
                                      f"{s:.6f}", f"{rank:.3f}", f"{aff:.2f}"]))
            out += [DASH, "", f"Protein {name}. Allele {hla}. Number of high binders {n_sb}."
                    f" Number of weak binders {n_wb}. Number of peptides {len(rows)}", "", SEP]
    write_out(a, out, xls)


if __name__ == "__main__":
    main()
