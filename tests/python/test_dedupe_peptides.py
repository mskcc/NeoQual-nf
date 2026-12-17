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
HLA_STRING = "HLA-A02:01,HLA-B07:02"          # the spelling the pipeline passes netMHCpan -a
AA = "ACDEFGHIKLMNPQRSTVWY"
FX = HERE.parent / "fixtures" / "netmhc"
PROBE = FX / "real_probe"                      # real netMHCpan 4.1b probes committed by N3
REAL = FX / "dedupe"                           # real_big.* : the note's 6-record fixture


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
    out = ex.expand(results, exp_path, alleles=HLA_STRING)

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
            assert block == sorted(block, key=ex.tie_key)
    # allele-outer, record-in-FASTA-order layout
    assert [(r[1], r[10]) for r in out] == sorted(
        [(r[1], r[10]) for r in out],
        key=lambda t: (ALLELES.index(t[0]), [n for n, _s in records].index(t[1])))


def test_row_count_closed_form(tmp_path):
    records = [("V000001_W", synth(7)), ("V000002_W", synth(8))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    out = ex.expand(results, exp_path, alleles=HLA_STRING)
    assert len(out) == len(ALLELES) * sum(len(kmers(s)) for _n, s in records)
    assert len(out) == len(ALLELES) * len(expansion)

    # kill check 1: a build that silently loses one row must trip the closed-form assertion
    # itself (nothing else can catch it), with a message naming both factors.
    real_build = ex.build_rows
    try:
        ex.build_rows = lambda *a, **kw: real_build(*a, **kw)[:-1]
        with pytest.raises(ValueError) as e:
            ex.expand(results, exp_path, alleles=HLA_STRING)
    finally:
        ex.build_rows = real_build
    msg = str(e.value)
    assert msg == (f"expanded row count {len(out) - 1} != the closed form {len(ALLELES)} alleles "
                   f"x {len(expansion)} expansion rows = {len(out)}")

    # kill check 2: dropping one expansion row leaves a result nobody asked for
    rows = pathlib.Path(exp_path).read_text().splitlines()
    short = tmp_path / "short.tsv"
    short.write_text("\n".join(rows[:-1]) + "\n")
    with pytest.raises(ValueError) as e:
        ex.expand(results, short, alleles=HLA_STRING)
    assert "no requesting record" in str(e.value)


def test_unmatched_sequence_raises(tmp_path):
    """A requested (allele, sequence) with no result row fails loudly, never silently drops."""
    records = [("V000001_W", synth(9))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    head, rows = read_tsv(results)
    dropped = rows[0][2]
    trimmed = write_tsv(tmp_path / "trimmed.tsv", [r for r in rows if r[2] != dropped])
    with pytest.raises(ValueError) as e:
        ex.expand(trimmed, exp_path, alleles=HLA_STRING)
    assert "missing" in str(e.value) and dropped in str(e.value)


def test_unused_result_raises(tmp_path):
    """A result row no record asked for (stale/foreign chunk) fails loudly."""
    records = [("V000001_W", synth(11))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    head, rows = read_tsv(results)
    extra = rows + [fake_row(1, ALLELES[0], "WWWWWWWWW", "PEPLIST")]
    with pytest.raises(ValueError) as e:
        ex.expand(write_tsv(tmp_path / "extra.tsv", extra), exp_path, alleles=HLA_STRING)
    assert "no requesting record" in str(e.value) and "WWWWWWWWW" in str(e.value)


def test_fasta_mode_results_refused(tmp_path):
    """Handing expand a FASTA-mode TSV (Identity != PEPLIST) is an error, not a silent pass."""
    records = [("V000001_W", synth(12))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    bad = write_tsv(tmp_path / "fasta_mode.tsv", fake_fasta_run(records))
    with pytest.raises(ValueError) as e:
        ex.expand(bad, exp_path, alleles=HLA_STRING)
    assert "PEPLIST" in str(e.value)


def test_dedupe_values_equal_plain_run_under_fake_netmhc(tmp_path):
    """Dedupe+expand == plain FASTA run by VALUES (row set), not bytes (ties are not ordered)."""
    gene = synth(13, 80)
    records = [("V000001_W", gene[0:30]), ("V000002_W", gene[10:40]), ("V000003_W", synth(14))]
    plain = fake_fasta_run(records)
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    out = ex.expand(results, exp_path, alleles=HLA_STRING)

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
                        "--expansion", str(exp_path), "--alleles", HLA_STRING,
                        "--out", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    head, rows = read_tsv(out)
    assert head == list(ex.TSV_COLS)
    assert len(rows) == len(ALLELES) * len(expansion)


# --- non-standard residues, short records (real-binary probes) --------------------------------

def test_nonstandard_residues_mapped_to_x():
    """`*` and U/B/Z/J/O become X; standard residues and an existing X are untouched."""
    assert dp.normalise_residues("MYPLMSFVRSALD*AGRI") == ("MYPLMSFVRSALDXAGRI", 1)
    assert dp.normalise_residues("GQESLGEEGLSEUBZJOQ") == ("GQESLGEEGLSEXXXXXQ", 5)
    assert dp.normalise_residues("ACDEFGHIKX") == ("ACDEFGHIKX", 0)
    assert dp.normalise_residues("acdefghik") == ("ACDEFGHIK", 0)


@pytest.mark.parametrize("probe", ["mixed", "odd"])
def test_enumeration_matches_real_probe(probe):
    """Enumeration == the real netMHCpan 4.1b peptide set, `*`/UBZJO records included.

    Fixtures are N3's committed real-binary probes (tests/fixtures/netmhc/real_probe): mixed.fa
    holds STAR_M (`...SALD*AGRI...` -> `MSFVRSALDX`) and XRES_M, odd.fa holds ODD_M
    (`...LSEUBZJOQQ...` -> `LSEXXXXXQ`). Before the substitution 19 (id, pos, peptide) triples
    differed on these records.
    """
    _unique, expansion = dp.enumerate_unique([str(PROBE / f"{probe}.fa")])
    _head, real = read_tsv(PROBE / f"{probe}_netmhcpan.output.MUT.tsv")
    mine = {(name, pos, pep) for name, pos, _k, pep in expansion}
    assert mine == {(r[10], int(r[0]), r[2]) for r in real}
    assert any("X" in pep for _n, _p, pep in mine)   # the substituted windows


def test_short_records_skipped_and_counted():
    """A record shorter than every length scores nothing and is NOT an error (real binary: 0 rows)."""
    metrics = {}
    unique, expansion = dp.enumerate_unique([str(PROBE / "mixed.fa")], metrics=metrics)
    assert metrics["n_records"] == 5 and metrics["n_short_records"] == 1   # SH8_M is 8 aa
    assert {name for name, _p, _k, _s in expansion} == {"XRES_M", "STAR_M", "EX9_M", "EX10_M"}
    assert metrics["n_expansion_rows"] == len(expansion)
    assert metrics["n_unique_peptides"] == len(unique)
    assert metrics["n_nonstandard_residues"] == 1 and metrics["n_records_with_nonstandard"] == 1
    # EX9_M (9 aa) gives 1 row and EX10_M (10 aa) gives 3, as the real probe printed
    assert len([1 for n, _p, _k, _s in expansion if n == "EX9_M"]) == 1
    assert len([1 for n, _p, _k, _s in expansion if n == "EX10_M"]) == 3


def test_scatter_fixture_with_short_record_enumerates():
    """N3's scatter fixtures (one 8-aa record) must enumerate, not raise."""
    for side in ("MUT", "WT"):
        metrics = {}
        _unique, expansion = dp.enumerate_unique(
            [str(FX / "scatter" / f"scatter.{side}.sequences.fa")], metrics=metrics)
        assert expansion
        assert metrics["n_short_records"] >= 1
        assert metrics["n_records"] > metrics["n_short_records"]


def test_all_short_fasta_is_an_empty_run(tmp_path):
    """shortonly.fa scored zero rows for real; dedupe+expand must handle that without raising."""
    metrics = {}
    unique, expansion = dp.enumerate_unique([str(PROBE / "shortonly.fa")], metrics=metrics)
    assert unique == [] and expansion == []
    assert metrics["n_records"] == 2 and metrics["n_short_records"] == 2
    _head, real = read_tsv(PROBE / "shortonly_netmhcpan.output.MUT.tsv")
    assert real == []                                     # the real binary printed no data row

    exp_path = tmp_path / "expansion.tsv"
    dp.write_expansion(exp_path, expansion)
    empty = write_tsv(tmp_path / "empty.tsv", [])
    assert ex.expand(empty, exp_path, alleles=HLA_STRING) == []
    # ... but results that are NOT empty against an empty expansion still raise
    noisy = write_tsv(tmp_path / "noisy.tsv",
                      [fake_row(1, a, "WWWWWWWWW", "PEPLIST") for a in ALLELES])
    with pytest.raises(ValueError) as e:
        ex.expand(noisy, exp_path, alleles=HLA_STRING)
    assert "expansion requests no peptide" in str(e.value)


def test_repeated_kmer_in_one_record(tmp_path):
    """The same k-mer at many positions: one unique peptide, one expansion row per position."""
    fa = write_fa(tmp_path / "polyA.fa", [("V000001_W", "A" * 18)])
    unique, expansion = dp.enumerate_unique([fa], lengths=(9,))
    assert unique == ["A" * 9]
    assert [pos for _n, pos, _k, _s in expansion] == list(range(1, 11))   # 10 rows, pos 1..10
    unique2, expansion2 = dp.enumerate_unique([fa])
    assert unique2 == ["A" * 9, "A" * 10]                                 # sorted, one per length
    assert len(expansion2) == 19

    # and every one of those rows comes back out of the expansion
    exp_path = tmp_path / "expansion.tsv"
    dp.write_expansion(exp_path, expansion2)
    results = write_tsv(tmp_path / "pep.tsv", fake_pep_run(unique2))
    out = ex.expand(results, exp_path, alleles=HLA_STRING)
    assert len(out) == len(ALLELES) * 19
    assert sorted(int(r[0]) for r in out if r[1] == ALLELES[0] and len(r[2]) == 9) == list(range(1, 11))


# --- expected alleles ---------------------------------------------------------------------------

def test_results_missing_an_allele_raises(tmp_path):
    """A results file that lost a whole allele block is not a valid run for the asked-for HLAs."""
    records = [("V000001_W", synth(16))]
    unique, expansion, results, exp_path = _fixture(tmp_path, records)
    _head, rows = read_tsv(results)
    one = write_tsv(tmp_path / "one_allele.tsv", [r for r in rows if r[1] == ALLELES[0]])
    with pytest.raises(ValueError) as e:
        ex.expand(one, exp_path, alleles=HLA_STRING)
    assert "missing ['HLA-B0702']" in str(e.value)
    # the same file is accepted when only that allele was asked for
    assert len(ex.expand(one, exp_path, alleles="HLA-A02:01")) == len(expansion)
    # an allele nobody asked for is just as loud
    with pytest.raises(ValueError) as e:
        ex.expand(results, exp_path, alleles="HLA-A02:01")
    assert "unexpected ['HLA-B0702']" in str(e.value)


def test_allele_spelling_is_canonical():
    assert ex.canonical_allele("HLA-A02:01") == ex.canonical_allele("HLA-A*02:01")


# --- real-binary equivalence, in tree ------------------------------------------------------------

def _real_big():
    """(expansion, real plain rows, real peptide-list rows) for the pinned real-binary fixture."""
    _unique, expansion = dp.enumerate_unique([str(REAL / "real_big.fa")])
    _h1, plain = read_tsv(REAL / "real_big.plain.tsv")
    _h2, peplist = read_tsv(REAL / "real_big.peplist.tsv")
    return expansion, plain, peplist


def test_real_binary_expand_equals_plain_run_values(tmp_path):
    """Real netMHCpan 4.1b: expand(peptide-list) == plain FASTA run by values (not by bytes)."""
    expansion, plain, peplist = _real_big()
    exp_path = tmp_path / "expansion.tsv"
    dp.write_expansion(exp_path, expansion)
    out = ex.expand(str(REAL / "real_big.peplist.tsv"), exp_path, alleles=HLA_STRING)
    assert len(out) == len(plain) == 2 * len(expansion)
    assert sorted(map(tuple, out)) == sorted(map(tuple, plain))
    assert out != plain                      # bytes differ inside printed-score ties: documented


def test_dedupe_wtdict_first_row_values_match_plain_run(tmp_path):
    """The WT affinity generate_input keeps must not change when rows are re-ordered.

    Pinned generate_input.py 1.6.1 line 576 builds
    ``no_positon_ID = Identity[:-2] + "_" + str(len(peptide)) + "_" + MHC.split("-")[1]
    .replace(":", "").replace("*", "")`` and stores ``affinity`` only on the FIRST row for that
    key (``if no_positon_ID not in WTdict``), so the first row of each (record, length, allele)
    group decides the WT affinity. Reimplemented here over the real plain run and the expanded
    peptide-list run of the same fixtures.

    Measured exposure (all three real-binary fixtures, 606 rows, 150 of them in printed-score tie
    groups, 42 keys): 0 keys whose TOP printed score is tied with differing affinities, so the
    expected residual is 0. It is asserted, not assumed.
    """
    def wtdict_affinity(rows):
        out = {}
        for r in rows:
            key = f"{r[10][:-2]}_{len(r[2])}_{r[1].split('-')[1].replace(':', '').replace('*', '')}"
            if key not in out:                                  # FIRST row wins (L576)
                out[key] = r[15]
        return out

    cases = [("real_big", str(REAL / "real_big.fa"), REAL / "real_big.plain.tsv",
              REAL / "real_big.peplist.tsv")]
    for probe in ("mixed", "odd"):
        cases.append((probe, str(PROBE / f"{probe}.fa"),
                      PROBE / f"{probe}_netmhcpan.output.MUT.tsv", None))

    exposed = 0
    for name, fa, plain_path, pep_path in cases:
        _unique, expansion = dp.enumerate_unique([fa])
        _h, plain = read_tsv(plain_path)
        if pep_path is not None:
            results = str(pep_path)
        else:
            # No peptide-list run exists for the probes; derive one from the plain run. Sound
            # because peptide-list mode was measured to reproduce every per-peptide column for
            # each (allele, peptide) (note section 5.1) - verified again here for duplicates.
            seen = {}
            for r in plain:
                k = (r[1], r[2])
                if k in seen:
                    assert seen[k][3:10] + seen[k][11:] == r[3:10] + r[11:], (name, k)
                seen.setdefault(k, r)
            results = write_tsv(tmp_path / f"{name}.peplist.tsv",
                                [["1"] + r[1:10] + ["PEPLIST"] + r[11:] for r in seen.values()])
        exp_path = tmp_path / f"{name}.expansion.tsv"
        dp.write_expansion(exp_path, expansion)
        alleles = ",".join(dict.fromkeys(r[1] for r in plain))
        out = ex.expand(results, exp_path, alleles=alleles)
        want, got = wtdict_affinity(plain), wtdict_affinity(out)
        assert set(got) == set(want), name
        assert got == want, (name, [k for k in want if got[k] != want[k]])
        # exposure metric: keys whose top printed score_el is tied with differing affinities
        groups = {}
        for r in plain:
            groups.setdefault((r[10][:-2], len(r[2]), r[1]), []).append(r)
        for g in groups.values():
            top = max(float(x[11]) for x in g)
            tied = [x for x in g if float(x[11]) == top]
            if len(tied) > 1 and len({x[15] for x in tied}) > 1:
                exposed += 1
    assert exposed == 0, f"{exposed} keys are tie-order exposed; the residual is no longer zero"


def test_mode_policy_matches_the_documented_table():
    """meta.yml carries the off|wt|all table Step 3's Groovy must follow; it cannot drift silently."""
    meta = (HERE.parent.parent / "modules" / "local" / "netmhc" / "dedupe" / "meta.yml").read_text()
    rows = [ln.strip().strip("|").split("|") for ln in meta.splitlines()
            if ln.strip().startswith("|") and "dedupe_applies" not in ln]
    table = {(c[0].strip(), c[1].strip()): c[2].strip()
             for c in rows if len(c) == 3 and c[0].strip() in dp.MODES}
    assert len(table) == 6, table
    for (mode, side), applies in table.items():
        assert applies in ("yes", "no")
        assert dp.dedupe_applies(mode, side) is (applies == "yes"), (mode, side)


# --- the restored Identity is the one netMHCpan itself prints (N4b) ------------------------

def test_record_id_follows_the_netmhcpan_name_rule(tmp_path):
    """A >15-character or odd-charactered header must reach the expansion TRUNCATED and mapped.

    Otherwise the dedupe route writes an Identity the plain FASTA route never produced, and
    generate_input matches different rows (the 16-character chr-prefixed indel name of the
    id-encoding note, §1.2/L4). The rename route's 9-character ids are unaffected.
    """
    seq = "ACDEFGHIKLMNPQRST"
    fa = tmp_path / "raw.MUT.sequences.fa"
    fa.write_text(f">chr22_12345678_MT_M extra words here\n{seq}\n"
                  f">has.dots|and:colons_M\n{seq}\n"
                  f">V1_M\n{seq}\n")
    metrics = {}
    _unique, expansion = dp.enumerate_unique([str(fa)], metrics=metrics)
    ids = sorted({row[0] for row in expansion})
    assert ids == ["V1_M", "chr22_12345678_", "has_dots_and_co"]
    assert all(len(i) <= 15 for i in ids)
    assert metrics["n_ids_mangled"] == 2            # V1_M is already netMHCpan-safe
    assert dp.netmhc_identity("V1_M") == "V1_M"


def test_two_headers_colliding_under_the_name_rule_raise(tmp_path):
    """The legacy silent mis-assignment (note §2.2) becomes a loud failure on the dedupe route."""
    seq = "ACDEFGHIKLMNPQRST"
    fa = tmp_path / "raw.MUT.sequences.fa"
    fa.write_text(f">chr22_12345678_MT_M\n{seq}\n>chr22_12345678_WT_M\n{seq}\n")
    with pytest.raises(ValueError, match=r"duplicate record id chr22_12345678_ "):
        dp.enumerate_unique([str(fa)])


def test_identity_rule_matches_the_real_binary_on_whitespace_headers(tmp_path):
    """Real netMHCpan 4.1b (tests/fixtures/netmhc/real_probe/hdr.fa): Identity is the WHOLE header
    line mangled (spaces and tabs -> _) and truncated to 15, NOT the first whitespace token."""
    fa = PROBE / "hdr.fa"
    real = [ln.split("\t") for ln in (PROBE / "hdr_netmhcpan.output.MUT.tsv").read_text()
            .splitlines()[1:] if ln]
    _u, expansion = dp.enumerate_unique([str(fa)])
    got = [r[0] for r in expansion]                 # one 9-mer per record, file order
    want = [r[10] for r in real]
    assert sorted(got) == sorted(want)
    assert "ab_cdefghijklmn" in got and "x_y_z_extra_wor" in got   # first-token rule would differ


@pytest.mark.parametrize("header", [" lead_M", "trail_M ", "trail_M\t"])
def test_header_with_edge_whitespace_is_refused(tmp_path, header):
    fa = tmp_path / "e.fa"
    fa.write_text(f">{header}\nMYPLMSFVR\n")
    with pytest.raises(ValueError, match="leading or trailing whitespace"):
        dp.enumerate_unique([str(fa)])
