"""Tests for bin/dedupe_peptides.py and bin/expand_netmhc.py (peptide-sequence dedupe).

All FASTAs are synthetic. Expected peptide sets and row counts are computed here from the
sequences, never from the code under test. netMHCpan is stood in for by a tiny deterministic fake
defined in this file (scores are a pure function of (peptide, allele), which is the property that
makes dedupe sound); tests/fixtures/netmhc/fake_netmhcpan.py (N3) is intentionally NOT used here
so this file stays independent of another task's in-flight fixtures.
"""
import hashlib
import json
import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import dedupe_peptides as dp  # noqa: E402
import expand_netmhc as ex  # noqa: E402

ALLELES = ["HLA-A*02:01", "HLA-B*07:02"]
AA = "ACDEFGHIKLMNPQRSTVWY"


def write_fa(path, records):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")
    return str(path)


def synth(seed, length=25):
    """Deterministic pseudo-protein (no randomness across runs)."""
    h = hashlib.sha256(str(seed).encode()).digest()
    out = []
    i = 0
    while len(out) < length:
        h = hashlib.sha256(h + bytes([i])).digest()
        out.extend(AA[b % 20] for b in h)
        i += 1
    return "".join(out[:length])


def kmers(seq, ks=(9, 10)):
    """What netMHCpan enumerates for one record: all 9-mers, then all 10-mers, 1-based pos."""
    return [(i + 1, k, seq[i:i + k]) for k in ks for i in range(len(seq) - k + 1)]


def score(pep, allele):
    h = hashlib.sha256((pep + "|" + allele).encode()).hexdigest()
    return int(h[:8], 16) / 0xFFFFFFFF


def fake_row(pos, allele, pep, identity):
    """One formatted-TSV row (the 16 columns format_netmhcpan_output.py writes)."""
    s = score(pep, allele)
    return [str(pos), allele, pep, pep[:9], "0", "0", "0", "0", "0", pep, identity,
            f"{s:.7f}", f"{100 * (1 - s):.3f}", f"{s:.6f}", f"{100 * (1 - s):.3f}",
            f"{50000 * (1 - s):.2f}"]


def fake_fasta_run(records, alleles=ALLELES):
    """Formatted TSV of a plain FASTA-mode run: allele outer, record inner, score_el desc."""
    rows = []
    for allele in alleles:
        for name, seq in records:
            block = [fake_row(pos, allele, pep, name) for pos, _k, pep in kmers(seq)]
            block.sort(key=lambda r: (-float(r[11]), int(r[0]), r[2]))
            rows.extend(block)
    return rows


def fake_pep_run(peptides, alleles=ALLELES):
    """Formatted TSV of a peptide-list run: pos always 1, Identity always PEPLIST."""
    rows = []
    for allele in alleles:
        block = [fake_row(1, allele, pep, "PEPLIST") for pep in peptides]
        block.sort(key=lambda r: (-float(r[11]), r[2]))
        rows.extend(block)
    return rows


def write_tsv(path, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(ex.TSV_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return str(path)


def read_tsv(path):
    lines = pathlib.Path(path).read_text().splitlines()
    return lines[0].split("\t"), [ln.split("\t") for ln in lines[1:] if ln]


# --- dedupe -----------------------------------------------------------------------------------

def test_wt_dedupe_reduces_unique_peptides(tmp_path):
    """Overlapping WT windows of two variants in one gene share k-mers; MUT windows do not."""
    gene = synth(1, 60)
    wt_records = [("V000001_W", gene[0:30]), ("V000002_W", gene[10:40])]
    mut_records = [("V000001_M", synth(2)), ("V000002_M", synth(3))]
    wt_fa = write_fa(tmp_path / "wt.fa", wt_records)
    mut_fa = write_fa(tmp_path / "mut.fa", mut_records)

    wt_unique, wt_exp = dp.enumerate_unique([wt_fa])
    mut_unique, mut_exp = dp.enumerate_unique([mut_fa])

    expected_wt_rows = sum(len(kmers(s)) for _n, s in wt_records)
    assert len(wt_exp) == expected_wt_rows
    assert len(wt_unique) == len({p for _n, s in wt_records for _pos, _k, p in kmers(s)})
    assert len(wt_unique) < expected_wt_rows          # the point of the exercise
    assert wt_unique == sorted(set(wt_unique))        # sorted + deduplicated
    # MUT records are unrelated sequences: nothing to gain
    assert len(mut_unique) == len(mut_exp)
    # expansion rows are exactly the rows a FASTA run would produce, in netMHCpan order
    assert wt_exp == [(name, pos, k, pep) for name, seq in wt_records for pos, k, pep in kmers(seq)]


def test_mutant_dedupe_off_by_default():
    """`netmhc_dedupe` defaults to off; `wt` never touches the MUT run."""
    assert dp.DEFAULT_MODE == "off"
    assert dp.dedupe_applies("off", "M") is False
    assert dp.dedupe_applies("off", "W") is False
    assert dp.dedupe_applies("wt", "M") is False
    assert dp.dedupe_applies("wt", "W") is True
    assert dp.dedupe_applies("all", "M") is True
    assert dp.dedupe_applies("all", "W") is True
    with pytest.raises(ValueError):
        dp.dedupe_applies("yes", "M")
    cfg = (HERE.parent.parent / "nextflow.config").read_text()
    assert "netmhc_dedupe              = 'off'" in cfg
    schema = json.loads((HERE.parent.parent / "nextflow_schema.json").read_text())
    entry = schema["$defs"]["pipeline_options"]["properties"]["netmhc_dedupe"]
    assert entry["default"] == "off" and entry["enum"] == list(dp.MODES)


def test_dedupe_cli_writes_pep_and_expansion(tmp_path):
    records = [("V000001_W", synth(4)), ("V000002_W", synth(4))]  # identical sequences
    fa = write_fa(tmp_path / "wt.fa", records)
    pep, exp = tmp_path / "unique.pep", tmp_path / "expansion.tsv"
    r = subprocess.run([sys.executable, str(BIN / "dedupe_peptides.py"), "--fasta", fa,
                        "--out-pep", str(pep), "--expansion", str(exp)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    peps = pep.read_text().split()
    assert peps == sorted(set(peps))
    assert len(peps) == len(kmers(records[0][1]))
    head, rows = read_tsv(exp)
    assert head == list(dp.EXPANSION_COLS)
    assert len(rows) == 2 * len(kmers(records[0][1]))


# --- expand -----------------------------------------------------------------------------------

def _fixture(tmp_path, records):
    unique, expansion = dp.enumerate_unique([write_fa(tmp_path / "in.fa", records)])
    results = write_tsv(tmp_path / "pep.tsv", fake_pep_run(unique))
    exp_path = tmp_path / "expansion.tsv"
    dp.write_expansion(exp_path, expansion)
    return unique, expansion, results, exp_path


def test_expand_restores_every_requested_row(tmp_path):
    records = [("V000001_W", synth(5)), ("V000002_W", synth(5)[5:] + synth(6)[:5])]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    out = ex.expand(results, exp_path)

    want = {(allele, name, pos, pep)
            for allele in ALLELES for name, seq in records for pos, _k, pep in kmers(seq)}
    got = {(r[1], r[10], int(r[0]), r[2]) for r in out}
    assert got == want
    # pos and Identity are restored (never PEPLIST / 1-for-everything)
    assert all(r[10] != "PEPLIST" for r in out)
    assert {r[10] for r in out} == {n for n, _s in records}
    # per-allele, per-record blocks sorted by score_el descending
    for allele in ALLELES:
        for name, _seq in records:
            block = [r for r in out if r[1] == allele and r[10] == name]
            assert block == sorted(block, key=lambda r: (-float(r[11]), int(r[0]), r[2]))
    # allele-outer, record-in-FASTA-order layout
    assert [(r[1], r[10]) for r in out] == sorted(
        [(r[1], r[10]) for r in out],
        key=lambda t: (ALLELES.index(t[0]), [n for n, _s in records].index(t[1])))


def test_row_count_closed_form(tmp_path):
    records = [("V000001_W", synth(7)), ("V000002_W", synth(8))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    out = ex.expand(results, exp_path)
    assert len(out) == len(ALLELES) * sum(len(kmers(s)) for _n, s in records)
    assert len(out) == len(ALLELES) * len(expansion)

    # kill check: drop one expansion row -> the closed-form assertion must fail
    rows = pathlib.Path(exp_path).read_text().splitlines()
    short = tmp_path / "short.tsv"
    short.write_text("\n".join(rows[:-1]) + "\n")
    with pytest.raises(ValueError) as e:
        ex.expand(results, short)
    assert "no requesting record" in str(e.value) or "row count" in str(e.value)


def test_unmatched_sequence_raises(tmp_path):
    """A requested (allele, sequence) with no result row fails loudly, never silently drops."""
    records = [("V000001_W", synth(9))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    head, rows = read_tsv(results)
    dropped = rows[0][2]
    trimmed = write_tsv(tmp_path / "trimmed.tsv", [r for r in rows if r[2] != dropped])
    with pytest.raises(ValueError) as e:
        ex.expand(trimmed, exp_path)
    assert "missing" in str(e.value) and dropped in str(e.value)


def test_unused_result_raises(tmp_path):
    """A result row no record asked for (stale/foreign chunk) fails loudly."""
    records = [("V000001_W", synth(11))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    head, rows = read_tsv(results)
    extra = rows + [fake_row(1, ALLELES[0], "WWWWWWWWW", "PEPLIST")]
    with pytest.raises(ValueError) as e:
        ex.expand(write_tsv(tmp_path / "extra.tsv", extra), exp_path)
    assert "no requesting record" in str(e.value) and "WWWWWWWWW" in str(e.value)


def test_fasta_mode_results_refused(tmp_path):
    """Handing expand a FASTA-mode TSV (Identity != PEPLIST) is an error, not a silent pass."""
    records = [("V000001_W", synth(12))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    bad = write_tsv(tmp_path / "fasta_mode.tsv", fake_fasta_run(records))
    with pytest.raises(ValueError) as e:
        ex.expand(bad, exp_path)
    assert "PEPLIST" in str(e.value)


def test_dedupe_values_equal_plain_run_under_fake_netmhc(tmp_path):
    """Dedupe+expand == plain FASTA run by VALUES (row set), not bytes (ties are not ordered)."""
    gene = synth(13, 80)
    records = [("V000001_W", gene[0:30]), ("V000002_W", gene[10:40]), ("V000003_W", synth(14))]
    plain = fake_fasta_run(records)
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    out = ex.expand(results, exp_path)

    assert len(out) == len(plain)
    assert sorted(map(tuple, out)) == sorted(map(tuple, plain))     # every column, every row
    # and the quality columns generate_input reads agree per (Identity, pos, peptide, MHC)
    key = lambda r: (r[10], r[0], r[2], r[1])  # noqa: E731
    vals = lambda r: (r[11], r[12], r[13], r[14], r[15], r[3], r[9])  # noqa: E731
    assert {key(r): vals(r) for r in out} == {key(r): vals(r) for r in plain}
    # the dedupe actually did something on this fixture
    assert len(unique) < len(expansion)


def test_expand_cli(tmp_path):
    records = [("V000001_W", synth(15))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    out = tmp_path / "expanded.tsv"
    r = subprocess.run([sys.executable, str(BIN / "expand_netmhc.py"), "--results", results,
                        "--expansion", str(exp_path), "--out", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    head, rows = read_tsv(out)
    assert head == list(ex.TSV_COLS)
    assert len(rows) == len(ALLELES) * len(expansion)
