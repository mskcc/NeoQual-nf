import pathlib
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import check_hla_equal as ch  # noqa: E402

A = "HLA-A*02:01,HLA-A*24:02,HLA-B*07:02,HLA-B*44:02,HLA-C*05:01,HLA-C*07:02"


def write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_identical_sets_pass(tmp_path):
    p = [write(tmp_path, "a", A + "\n"), write(tmp_path, "b", A + "\n")]
    ch.check_hla_equal(p)


def test_order_only_difference_passes(tmp_path):
    rev = ",".join(reversed(A.split(",")))
    p = [write(tmp_path, "a", A + "\n"), write(tmp_path, "b", rev)]
    assert ch.hla_sets(p)[0] == ch.hla_sets(p)[1]
    ch.check_hla_equal(p)


def test_one_allele_differs_fails(tmp_path):
    other = A.replace("HLA-C*07:02", "HLA-C*07:01")
    p = [write(tmp_path, "a", A), write(tmp_path, "b", other)]
    with pytest.raises(ValueError, match=r"HLA mismatch.*tumor index 1.*2 differing.*only in primary: HLA-C\*07:02; only in tB: HLA-C\*07:01"):
        ch.check_hla_equal(p, sample_ids=["tA", "tB"])


def test_extra_allele_fails(tmp_path):
    p = [write(tmp_path, "a", A), write(tmp_path, "b", A + ",HLA-C*08:01")]
    with pytest.raises(ValueError, match=r"HLA mismatch.*1 differing"):
        ch.check_hla_equal(p)


def test_empty_hla_raises(tmp_path):
    p = [write(tmp_path, "a", "\n"), write(tmp_path, "b", " \n")]
    with pytest.raises(ValueError, match="empty"):
        ch.check_hla_equal(p)


def test_single_file_passes(tmp_path):
    ch.check_hla_equal([write(tmp_path, "a", A)])


def test_third_tumor_differs_names_index(tmp_path):
    p = [write(tmp_path, n, A) for n in "ab"] + [write(tmp_path, "c", "HLA-A*02:01")]
    with pytest.raises(ValueError, match=r"tumor index 2.*5 differing"):
        ch.check_hla_equal(p)


def test_cli_exit_codes(tmp_path):
    a, b = write(tmp_path, "a", A), write(tmp_path, "b", "HLA-A*01:01")
    ok = subprocess.run([sys.executable, str(BIN / "check_hla_equal.py"), "--hla", a, a])
    bad = subprocess.run([sys.executable, str(BIN / "check_hla_equal.py"), "--hla", a, b],
                         capture_output=True, text=True)
    assert ok.returncode == 0
    assert bad.returncode != 0 and "HLA mismatch" in bad.stderr


RAW = "HLA-A\thla_a_02_01_01\thla_a_24_02_01\nHLA-B\thla_b_07_02_01\thla_b_44_02_01\n"


def test_homozygous_vs_missing_second_allele_fails(tmp_path):
    # {x,x} vs {x}: per-locus multisets differ even though flat sets are equal
    p = [write(tmp_path, "a", "HLA-A*02:01,HLA-A*02:01"), write(tmp_path, "b", "HLA-A*02:01")]
    with pytest.raises(ValueError, match=r"HLA mismatch.*1 differing"):
        ch.check_hla_equal(p)


def test_raw_identical_no_warning(tmp_path):
    s = [write(tmp_path, "a", A), write(tmp_path, "b", A)]
    r = [write(tmp_path, "ra", RAW), write(tmp_path, "rb", RAW)]
    assert ch.check_hla_equal(s, raw=r) == []


def test_synonymous_raw_difference_warns_but_passes(tmp_path):
    s = [write(tmp_path, "a", A), write(tmp_path, "b", A)]
    r = [write(tmp_path, "ra", RAW), write(tmp_path, "rb", RAW.replace("b_07_02_01", "b_07_02_02"))]
    warns = ch.check_hla_equal(s, raw=r, sample_ids=["tA", "tB"])
    assert len(warns) == 1 and "WARNING" in warns[0] and "tB" in warns[0]
    assert ch.raw_difference_count(r) == 2


def test_string_difference_fails_even_if_raw_also_differs(tmp_path):
    s = [write(tmp_path, "a", A), write(tmp_path, "b", A.replace("HLA-C*07:02", "HLA-C*07:01"))]
    r = [write(tmp_path, "ra", RAW), write(tmp_path, "rb", RAW.replace("b_07_02_01", "b_07_02_02"))]
    with pytest.raises(ValueError, match="HLA mismatch"):
        ch.check_hla_equal(s, raw=r)


def test_raw_empty_raises(tmp_path):
    s = [write(tmp_path, "a", A), write(tmp_path, "b", A)]
    r = [write(tmp_path, "ra", RAW), write(tmp_path, "rb", "HLA-A\nHLA-B\n")]
    with pytest.raises(ValueError, match="empty"):
        ch.check_hla_equal(s, raw=r)


def test_cli_raw_warns_and_writes_metrics(tmp_path):
    s = [write(tmp_path, "a", A), write(tmp_path, "b", A)]
    r = [write(tmp_path, "ra", RAW), write(tmp_path, "rb", RAW.replace("b_07_02_01", "b_07_02_02"))]
    m = tmp_path / "m.tsv"
    out = subprocess.run([sys.executable, str(BIN / "check_hla_equal.py"), "--hla", *s, "--raw", *r,
                          "--metrics", str(m), "--sample-ids", "tA", "tB"], capture_output=True, text=True)
    assert out.returncode == 0 and "WARNING" in out.stderr
    assert m.read_text() == "metric\tvalue\nn_raw_only_differences\t2\n"


def test_locus_differences_per_locus_rows(tmp_path):
    b = A.replace("HLA-C*07:02", "HLA-C*07:01").replace("HLA-A*24:02", "HLA-A*24:03")
    rows = ch.locus_differences([write(tmp_path, "a", A), write(tmp_path, "b", b)], sample_ids=["tA", "tB"])
    assert rows == [
        (1, "tB", "HLA-A", "HLA-A*24:02", "HLA-A*24:03"),
        (1, "tB", "HLA-C", "HLA-C*07:02", "HLA-C*07:01"),
    ]


def test_locus_differences_equal_is_empty(tmp_path):
    assert ch.locus_differences([write(tmp_path, "a", A), write(tmp_path, "b", A)]) == []


def test_cli_failed_report_mismatch_exits_zero_and_writes_report(tmp_path):
    b = A.replace("HLA-B*44:02", "HLA-B*44:03")
    rep, m = tmp_path / "FAILED.tsv", tmp_path / "m.tsv"
    out = subprocess.run([sys.executable, str(BIN / "check_hla_equal.py"),
                          "--hla", write(tmp_path, "a", A), write(tmp_path, "b", b),
                          "--sample-ids", "tA", "tB", "--metrics", str(m), "--failed-report", str(rep)],
                         capture_output=True, text=True)
    assert out.returncode == 0 and "HLA mismatch" in out.stderr
    assert rep.read_text().splitlines() == [
        "tumor_index\tsample_id\tprimary_sample_id\tlocus\tonly_in_primary\tonly_in_tumor",
        "1\ttB\ttA\tHLA-B\tHLA-B*44:02\tHLA-B*44:03",
    ]
    assert m.read_text() == "metric\tvalue\nn_raw_only_differences\t0\n"


def test_cli_failed_report_not_written_when_equal(tmp_path):
    rep = tmp_path / "FAILED.tsv"
    out = subprocess.run([sys.executable, str(BIN / "check_hla_equal.py"),
                          "--hla", write(tmp_path, "a", A), write(tmp_path, "b", A),
                          "--failed-report", str(rep)], capture_output=True, text=True)
    assert out.returncode == 0 and not rep.exists()


def test_cli_failed_report_does_not_swallow_empty_input(tmp_path):
    # unreadable input is never a per-patient "mismatch": still a hard error, no report
    rep = tmp_path / "FAILED.tsv"
    out = subprocess.run([sys.executable, str(BIN / "check_hla_equal.py"),
                          "--hla", write(tmp_path, "a", A), write(tmp_path, "b", ""),
                          "--failed-report", str(rep)], capture_output=True, text=True)
    assert out.returncode == 1 and "empty" in out.stderr and not rep.exists()
