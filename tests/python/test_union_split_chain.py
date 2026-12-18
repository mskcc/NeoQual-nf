"""Union -> GBCMS site list -> (fake) GBCMS --omaf -> splitter, with an EMPTY Hugo_Symbol.

Ruling 20 writes an empty union Hugo_Symbol as `Unknown` in the site list; GBCMS echoes the site
list's value into its table, so the splitter must compare the union side through the same
placeholder or it fails the patient after GBCMS has run (FW3 re-review I1). Real scripts
(union_maf.main with the fixture FASTA, split_genotyped_maf.main) and the fixture's fake GBCMS
over the fixture BAMs; nothing is mocked."""
import csv
import importlib.util
import pathlib
import sys

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
FX = HERE.parent / "fixtures" / "multisample"
sys.path.insert(0, str(BIN))
import split_genotyped_maf as sgm  # noqa: E402
import union_maf as um  # noqa: E402

_spec = importlib.util.spec_from_file_location("fake_gbcms", FX / "fake_gbcms.py")
fake = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fake)


def tumor_maf(path, rows_idx, blank_hugo_gene):
    """A tumor MAF cut from the committed site-list fixture (6 sites on the 2 kb ref.fa), the
    gbcms_pad column dropped, Hugo_Symbol of `blank_hugo_gene` emptied."""
    lines = (FX / "gbcms_sites.maf").read_text().splitlines()
    header = lines[0].split("\t")
    keep = [i for i, c in enumerate(header) if c != "gbcms_pad"]
    hi = header.index("Hugo_Symbol")
    out = ["\t".join(header[i] for i in keep)]
    for li in rows_idx:
        f = lines[li].split("\t")
        if f[hi] == blank_hugo_gene:
            f[hi] = ""
        out.append("\t".join(f[i] for i in keep))
    path.write_text("\n".join(out) + "\n")
    return str(path)


def run_chain(tmp_path, blank="GENEA"):
    t1 = tumor_maf(tmp_path / "s1.maf", [1, 2, 3, 4], blank)
    t2 = tumor_maf(tmp_path / "s2.maf", [1, 4, 5, 6], blank)
    union, sites, umet = tmp_path / "pat.union.maf", tmp_path / "pat.gbcms_sites.maf", tmp_path / "um.tsv"
    rc = um.main(["--mafs", t1, t2, "--patient", "pat", "--out", str(union), "--metrics", str(umet),
                  "--fai", str(FX / "ref.fa.fai"), "--gbcms-sites", str(sites), "--fasta", str(FX / "ref.fa")])
    assert rc == 0
    gt = tmp_path / "pat.genotyped.maf"
    (tmp_path / "split").mkdir()
    fake.main(["--fasta", str(FX / "ref.fa"), "--maf", str(sites), "--omaf", "--output", str(gt),
               "--bam", f"s1:{FX / 'bams' / 's1.bam'}", "--bam", f"s2:{FX / 'bams' / 's2.bam'}"])
    rc = sgm.main(["--genotyped", str(gt), "--union", str(union), "--samples", "s1", "s2",
                   "--called", f"s1={t1}", f"s2={t2}", "--out-dir", str(tmp_path / "split"),
                   "--metrics", str(tmp_path / "gm.tsv"), "--max-zero-depth-frac", "1"])
    return rc, union, sites, gt, umet


def rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_empty_hugo_symbol_passes_union_gbcms_and_splitter(tmp_path):
    rc, union, sites, gt, umet = run_chain(tmp_path)
    assert rc == 0
    met = dict(ln.split("\t") for ln in umet.read_text().splitlines()[1:])
    assert met["n_empty_hugo"] == "1" and met["ref_check"] == "checked"
    # the site list and GBCMS's echo carry the placeholder; the union MAF and the per-sample
    # (PhyloWGS-bound) MAFs carry the real empty value from the union row
    assert [r["Hugo_Symbol"] for r in rows(sites) if r["Start_Position"] == "200"] == ["Unknown"]
    assert {r["Hugo_Symbol"] for r in rows(gt) if r["Start_Position"] == "200"} == {"Unknown"}
    assert [r["Hugo_Symbol"] for r in rows(union) if r["Start_Position"] == "200"] == [""]
    for s in ("s1", "s2"):
        split = rows(tmp_path / "split" / f"{s}.genotyped.maf")
        assert len(split) == 6
        assert [r["Hugo_Symbol"] for r in split if r["Start_Position"] == "200"] == [""]


def test_control_no_empty_hugo(tmp_path):
    rc, *_ = run_chain(tmp_path, blank="NO_SUCH_GENE")
    assert rc == 0


def test_a_real_hugo_disagreement_still_fails(tmp_path):
    """The placeholder applies to an EMPTY union value only: GBCMS echoing `Unknown` for a union
    row that has a gene name is still a disagreement."""
    rc, union, sites, gt, _ = run_chain(tmp_path, blank="NO_SUCH_GENE")
    g = rows(gt)
    for r in g:
        if r["Start_Position"] == "600":
            r["Hugo_Symbol"] = "Unknown"
    with open(gt, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(g[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(g)
    (tmp_path / "split2").mkdir()
    rc = sgm.main(["--genotyped", str(gt), "--union", str(union), "--samples", "s1", "s2",
                   "--called", f"s1={tmp_path / 's1.maf'}", f"s2={tmp_path / 's2.maf'}",
                   "--out-dir", str(tmp_path / "split2"), "--metrics", str(tmp_path / "gm2.tsv"),
                   "--max-zero-depth-frac", "1"])
    assert rc == 1
