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
    with pytest.raises(ValueError, match=r"HLA mismatch.*tumor index 1.*2 differing"):
        ch.check_hla_equal(p)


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
