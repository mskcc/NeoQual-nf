"""Tests for bin/rename_peptide_ids.py and bin/restore_peptide_ids.py (option B ids).

All fixtures are synthetic. Legacy ids are generateMutFasta/generate_input ``makeID`` names;
the expected values in ``PINNED_IDS`` were produced by the pinned neoantigen-utils 1.6.1
``generate_input.makeID`` (not by the code under test).
"""
import pathlib
import re
import subprocess
import sys

import pytest

HERE = pathlib.Path(__file__).parent
BIN = HERE.parent.parent / "bin"
sys.path.insert(0, str(BIN))
import rename_peptide_ids as rn  # noqa: E402
import restore_peptide_ids as rs  # noqa: E402

MAF_COLS = [
    "Hugo_Symbol", "Chromosome", "Start_Position", "Variant_Classification",
    "Variant_Type", "Reference_Allele", "Tumor_Seq_Allele2", "Transcript_ID",
    "HGVSp_Short",
]
TSV_HEADER = ("pos\tMHC\tpeptide\tcore\tOF\tGp\tGl\tIp\tIl\ticore\tIdentity\t"
              "score_el\trank_el\tscore_ba\trank_ba\taffinity")

# (chrom, start, ref, alt, classification) -> legacy MUT id, from the pinned makeID
PINNED_IDS = [
    (("1", "1000000", "C", "T", "Missense_Mutation"), "1KAA_MT_M"),
    (("1", "1099800", "C", "T", "Missense_Mutation"), "1KAA_MT_M"),
    (("1", "1000417", "C", "T", "Missense_Mutation"), "1KER_MT_M"),
    (("1", "1000470", "C", "T", "Missense_Mutation"), "1KER_MT_M"),
    (("chr22", "123456789", "-", "AAAG", "Frame_Shift_Ins"), "chr22MZW_FiAAA_M"),
    (("22", "123456789", "-", "AAAG", "Frame_Shift_Ins"), "22MZW_FiAAA_M"),
    (("X", "55555", "ACGTA", "-", "In_Frame_Del"), "XNFN_IdACG_M"),
    (("7", "140453136", "A", "T", "Nonsense_Mutation"), "7ONJ_XT_M"),
    (("3", "999", "G", "A", "Splice_Region"), "3YAY_SYA_M"),
    (("17", "7577120", "CC", "TT", "Missense_Mutation"), "17SPU_MTT_M"),
]


def maf_row(gene, chrom, pos, ref="C", alt="T", vc="Missense_Mutation", vt="SNP",
            tx="ENST00000000001", hgvsp="p.A100V"):
    return {"Hugo_Symbol": gene, "Chromosome": chrom, "Start_Position": str(pos),
            "Variant_Classification": vc, "Variant_Type": vt, "Reference_Allele": ref,
            "Tumor_Seq_Allele2": alt, "Transcript_ID": tx, "HGVSp_Short": hgvsp}


def write_maf(path, rows):
    lines = ["#version 2.4", "\t".join(MAF_COLS)]
    lines += ["\t".join(r[c] for c in MAF_COLS) for r in rows]
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def write_fasta(path, records):
    path.write_text("".join(f">{h}\n{s}\n" for h, s in records))
    return str(path)


def read_fasta(path):
    recs = []
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith(">"):
            recs.append([line[1:], ""])
        elif line:
            recs[-1][1] += line
    return [tuple(r) for r in recs]


def read_tsv(path):
    lines = pathlib.Path(path).read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t"))) for ln in lines[1:]]


def legacy(row, suffix="M"):
    return rn.legacy_key(row) + "_" + suffix


def netmhc_name(name):
    """What netMHCpan-4.1 does to the first header token (measured, see the id note)."""
    return re.sub(r"[^A-Za-z0-9_-]", "_", name)[:15]


def run_rename(tmp_path, records, rows, tag="mut"):
    fa = write_fasta(tmp_path / f"{tag}.fa", records)
    maf = write_maf(tmp_path / "in.maf", rows)
    out = tmp_path / f"{tag}.renamed.fa"
    side = tmp_path / f"{tag}.peptide_ids.tsv"
    coll = tmp_path / f"{tag}.collisions.tsv"
    stats = rn.rename_fasta(fa, str(out), str(side), maf=maf, collisions_out=str(coll))
    return stats, out, side, coll


def fake_netmhc_tsv(path, fasta_records):
    """Formatted-TSV shape: one row per 9-mer, Identity = the (truncated) FASTA name."""
    rows = [TSV_HEADER]
    for name, seq in fasta_records:
        for i in range(len(seq) - 8):
            pep = seq[i:i + 9]
            rows.append("\t".join([str(i + 1), "HLA-A*02:01", pep, pep, "0", "0", "0", "0",
                                   "0", pep, netmhc_name(name), "0.1", "5.0", "0.2", "6.0",
                                   "1234.5"]))
    path.write_text("\n".join(rows) + "\n")
    return str(path)


# --------------------------------------------------------------------------------------------

@pytest.mark.parametrize("variant,expected", PINNED_IDS)
def test_legacy_key_matches_pinned_encoder(variant, expected):
    c, p, r, a, v = variant
    row = {"Chromosome": c, "Start_Position": p, "Reference_Allele": r,
           "Tumor_Seq_Allele2": a, "Variant_Classification": v}
    assert rn.legacy_key(row) + "_M" == expected


def test_rename_length_budget_is_9_of_15(tmp_path):
    rows = [maf_row(f"G{i}", "1", 2000000 + 1000 * i, alt="ACGT"[i % 4]) for i in range(40)]
    recs = [(legacy(r), "MAAAAAAAAAAK") for r in rows]
    stats, out, side, _ = run_rename(tmp_path, recs, rows)
    names = [h for h, _ in read_fasta(out)]
    assert stats["n_records"] == 40
    assert all(re.fullmatch(r"V[0-9A-Z]{6}_M", n) for n in names)
    assert all(len(n) == 9 for n in names)
    assert all(netmhc_name(n) == n for n in names)  # survives charset map + 15-char cut
    assert rn.new_id(36 ** 6 - 1, "M") == "VZZZZZZ_M"
    with pytest.raises(ValueError, match="capacity"):
        rn.new_id(36 ** 6, "M")


def test_new_ids_unique(tmp_path):
    rows = [maf_row(f"G{i}", "1", 3000000 + 7919 * i) for i in range(300)]
    recs = [(legacy(r), "MKKKKKKKKKKR") for r in rows]
    _, out, side, _ = run_rename(tmp_path, recs, rows)
    names = [h for h, _ in read_fasta(out)]
    assert len(names) == 300
    assert len(set(names)) == 300
    assert len({netmhc_name(n) for n in names}) == 300
    assert [r["new_id"] for r in read_tsv(side)] == names


def test_roundtrip_restores_legacy_ids(tmp_path):
    rows = [maf_row("GA", "1", 1000000), maf_row("GB", "2", 5000017, alt="G"),
            maf_row("GC", "X", 55555, ref="ACGTA", alt="-", vc="In_Frame_Del", vt="DEL")]
    recs = [(legacy(r), seq) for r, seq in
            zip(rows, ["AVAAAAAAAAAA", "MKLVVVVVVVVVQ", "PPPPPPPPPPPPPPP"])]
    _, out, side, coll = run_rename(tmp_path, recs, rows)
    renamed = read_fasta(out)
    assert [s for _, s in renamed] == [s for _, s in recs]  # sequences untouched

    legacy_tsv = fake_netmhc_tsv(tmp_path / "legacy.tsv", recs)
    new_tsv = fake_netmhc_tsv(tmp_path / "new.tsv", renamed)
    restored = tmp_path / "restored.tsv"
    n = rs.restore_tsv(new_tsv, str(side), str(restored))
    assert n == len(read_tsv(legacy_tsv)) > 0
    assert restored.read_text() == pathlib.Path(legacy_tsv).read_text()

    sc = read_tsv(side)
    assert [r["legacy_id"] for r in sc] == [h for h, _ in recs]
    assert [r["wt_or_mut"] for r in sc] == ["M", "M", "M"]
    assert [r["window_len"] for r in sc] == ["12", "13", "15"]
    assert [r["mutation_key"] for r in sc] == ["1_1000000_C_T", "2_5000017_C_G", "X_55555_ACGTA_D"]
    assert [r["hugo_symbol"] for r in sc] == ["GA", "GB", "GC"]
    assert [r["maf_row_index"] for r in sc] == ["0", "1", "2"]
    assert len(read_tsv(coll)) == 0


def test_two_variants_same_legacy_name_is_collision(tmp_path):
    a = maf_row("GENEX", "1", 1000000, tx="ENST10000001")
    b = maf_row("GENEY", "1", 1099800, tx="ENST10000002", hgvsp="p.A101V")
    c = maf_row("GENEZ", "5", 4400012, alt="A")
    assert legacy(a) == legacy(b) == "1KAA_MT_M"
    recs = [(legacy(a), "AVAAAAAAAAAA"), (legacy(c), "MDDDDDDDDDDE"), (legacy(b), "CVCCCCCCCCCC")]
    stats, out, side, coll = run_rename(tmp_path, recs, [a, c, b])
    assert stats["n_collisions"] == 1
    names = [h for h, _ in read_fasta(out)]
    assert names[0] != names[2]  # the two colliding variants must NOT share a new id
    cr = read_tsv(coll)
    assert len(cr) == 1
    assert cr[0]["legacy_id"] == "1KAA_MT_M"
    assert cr[0]["n_variants"] == "2"
    assert cr[0]["reason"] == "distinct_variants"
    assert cr[0]["mutation_keys"] == "1_1000000_C_T,1_1099800_C_T"
    assert cr[0]["hugo_symbols"] == "GENEX,GENEY"
    assert cr[0]["new_ids"] == f"{names[0]},{names[2]}"
    sc = read_tsv(side)
    assert [r["collision"] for r in sc] == ["True", "False", "True"]
    # positional assignment is exact when every MAF row produced a record
    assert [r["mutation_key"] for r in sc] == ["1_1000000_C_T", "5_4400012_C_A", "1_1099800_C_T"]


def test_collision_counted_when_only_one_variant_reached_the_fasta(tmp_path):
    # generate_input keys mutation_dict on makeID over ALL MAF rows (last row wins), so the
    # GENEX neoantigens would be reported as GENEY even though GENEY produced no record.
    a = maf_row("GENEX", "1", 1000000)
    b = maf_row("GENEY", "1", 1099800)
    stats, _, side, coll = run_rename(tmp_path, [(legacy(a), "AVAAAAAAAAAA")], [a, b])
    assert stats["n_collisions"] == 1
    cr = read_tsv(coll)
    assert cr[0]["n_records"] == "1" and cr[0]["n_variants"] == "2"
    assert read_tsv(side)[0]["variant_match"] == "ambiguous"


def test_duplicate_rows_of_one_variant_are_not_a_collision(tmp_path):
    a = maf_row("GENEX", "1", 1000000)
    recs = [(legacy(a), "AVAAAAAAAAAA"), (legacy(a), "AVAAAAAAAAAA")]
    stats, out, side, coll = run_rename(tmp_path, recs, [a, dict(a)])
    assert stats["n_collisions"] == 0
    assert len(read_tsv(coll)) == 0
    names = [h for h, _ in read_fasta(out)]
    assert len(set(names)) == 2


def test_same_variant_key_different_sequences_is_collision(tmp_path):
    a = maf_row("GENEX", "1", 1000000)
    b = dict(a, Transcript_ID="ENST99999999", Hugo_Symbol="GENEX2")
    recs = [(legacy(a), "AVAAAAAAAAAA"), (legacy(a), "AVAAAAAAAAAW")]
    stats, _, _, coll = run_rename(tmp_path, recs, [a, b])
    assert stats["n_collisions"] == 1
    assert read_tsv(coll)[0]["reason"] == "distinct_sequences"


def test_fail_on_collision_exits_nonzero_with_count(tmp_path):
    a, b = maf_row("GENEX", "1", 1000000), maf_row("GENEY", "1", 1099800)
    c, d = maf_row("GENEP", "1", 1000417), maf_row("GENEQ", "1", 1000470)
    recs = [(legacy(r), s) for r, s in
            zip([a, b, c, d], ["AVAAAAAAAAAA", "CVCCCCCCCCCC", "DVDDDDDDDDDD", "EVEEEEEEEEEE"])]
    fa = write_fasta(tmp_path / "m.fa", recs)
    maf = write_maf(tmp_path / "m.maf", [a, b, c, d])
    base = [sys.executable, str(BIN / "rename_peptide_ids.py"), "--fasta", fa, "--maf", maf,
            "--out-fasta", str(tmp_path / "o.fa"), "--sidecar", str(tmp_path / "s.tsv"),
            "--collisions", str(tmp_path / "c.tsv")]
    ok = subprocess.run(base, capture_output=True, text=True)
    assert ok.returncode == 0, ok.stderr
    bad = subprocess.run(base + ["--fail-on-collision"], capture_output=True, text=True)
    assert bad.returncode != 0
    assert "2 colliding legacy ids" in bad.stderr
    assert "1KAA_MT_M" in bad.stderr and "1KER_MT_M" in bad.stderr
    assert len(read_tsv(tmp_path / "c.tsv")) == 2  # report still written before failing


def test_restore_unknown_id_raises(tmp_path):
    a = maf_row("GA", "1", 1000000)
    _, out, side, _ = run_rename(tmp_path, [(legacy(a), "AVAAAAAAAAAA")], [a])
    renamed = read_fasta(out)
    tsv = fake_netmhc_tsv(tmp_path / "x.tsv", renamed + [("V0000ZZ_M", "QQQQQQQQQQ")])
    with pytest.raises(ValueError, match="V0000ZZ_M"):
        rs.restore_tsv(tsv, str(side), str(tmp_path / "r.tsv"))
    legacy_tsv = fake_netmhc_tsv(tmp_path / "l.tsv", [(legacy(a), "AVAAAAAAAAAA")])
    with pytest.raises(ValueError, match="1KAA_MT_M"):  # an un-renamed TSV is refused too
        rs.restore_tsv(legacy_tsv, str(side), str(tmp_path / "r2.tsv"))
    cli = subprocess.run([sys.executable, str(BIN / "restore_peptide_ids.py"), "--tsv", tsv,
                          "--sidecar", str(side), "--out", str(tmp_path / "r3.tsv")],
                         capture_output=True, text=True)
    assert cli.returncode != 0 and "V0000ZZ_M" in cli.stderr


def test_restore_refuses_tsv_without_identity_column(tmp_path):
    a = maf_row("GA", "1", 1000000)
    _, _, side, _ = run_rename(tmp_path, [(legacy(a), "AVAAAAAAAAAA")], [a])
    bad = tmp_path / "bad.tsv"
    bad.write_text("pos\tpeptide\n1\tAAAAAAAAA\n")
    with pytest.raises(ValueError, match="Identity"):
        rs.restore_tsv(str(bad), str(side), str(tmp_path / "r.tsv"))


def test_chr_prefixed_names_stay_distinct_mut_vs_wt(tmp_path):
    r = maf_row("GENEF", "chr22", 123456789, ref="-", alt="AAAG", vc="Frame_Shift_Ins", vt="INS")
    mut, wt = legacy(r, "M"), legacy(r, "W")
    assert (mut, len(mut)) == ("chr22MZW_FiAAA_M", 16)
    assert netmhc_name(mut) == netmhc_name(wt) == "chr22MZW_FiAAA_"  # the legacy hazard (L4)

    mrecs, wrecs = [(mut, "MKKKKRRRRRWWWWW")], [(wt, "MKKKKAAAAA")]
    _, mout, mside, _ = run_rename(tmp_path, mrecs, [r], tag="mut")
    _, wout, wside, _ = run_rename(tmp_path, wrecs, [r], tag="wt")
    mnew, wnew = read_fasta(mout)[0][0], read_fasta(wout)[0][0]
    assert netmhc_name(mnew) != netmhc_name(wnew)
    assert (mnew[:-2], mnew[-2:], wnew[-2:]) == (wnew[:-2], "_M", "_W")
    assert read_tsv(mside)[0]["chromosome"] == "chr22"

    for recs, out, side, want in ((mrecs, mout, mside, mut), (wrecs, wout, wside, wt)):
        tsv = fake_netmhc_tsv(tmp_path / f"{want}.tsv", read_fasta(out))
        dest = tmp_path / f"{want}.restored.tsv"
        rs.restore_tsv(tsv, str(side), str(dest))
        assert {row["Identity"] for row in read_tsv(dest)} == {want}  # full 16 chars back


def test_bare_integer_multi_transcript_headers_refused(tmp_path):
    a = maf_row("GA", "1", 1000000)
    recs = [(legacy(a), "AVAAAAAAAAAA"), ("1", "QQQQQQQQQQQ"), ("2", "RRRRRRRRRRR")]
    with pytest.raises(ValueError, match="2 bare-integer"):
        run_rename(tmp_path, recs, [a])


def test_fasta_id_absent_from_maf_raises(tmp_path):
    a, b = maf_row("GA", "1", 1000000), maf_row("GB", "2", 5000017)
    with pytest.raises(ValueError, match="not produced by any MAF row"):
        run_rename(tmp_path, [(legacy(b), "AVAAAAAAAAAA")], [a])


def test_mixed_mut_and_wt_records_refused(tmp_path):
    a = maf_row("GA", "1", 1000000)
    with pytest.raises(ValueError, match="mixes"):
        run_rename(tmp_path, [(legacy(a, "M"), "AVAAAAAAA"), (legacy(a, "W"), "AAAAAAAAA")], [a])


def test_outputs_never_overwrite_inputs_through_a_symlink(tmp_path):
    # Nextflow stages inputs as symlinks; an output path that resolves to the input must be
    # refused, not written through (that would rewrite the source file).
    a = maf_row("GA", "1", 1000000)
    fa = write_fasta(tmp_path / "in.fa", [(legacy(a), "AVAAAAAAAAAA")])
    maf = write_maf(tmp_path / "in.maf", [a])
    before = pathlib.Path(fa).read_text()
    link = tmp_path / "link.fa"
    link.symlink_to(fa)
    with pytest.raises(ValueError, match="overwrite"):
        rn.rename_fasta(fa, str(link), str(tmp_path / "s.tsv"), maf=maf,
                        collisions_out=str(tmp_path / "c.tsv"))
    assert pathlib.Path(fa).read_text() == before
    side = tmp_path / "s2.tsv"
    rn.rename_fasta(fa, str(tmp_path / "o.fa"), str(side), maf=maf,
                    collisions_out=str(tmp_path / "c2.tsv"))
    tsv = fake_netmhc_tsv(tmp_path / "t.tsv", read_fasta(tmp_path / "o.fa"))
    tsv_before = pathlib.Path(tsv).read_text()
    tlink = tmp_path / "tlink.tsv"
    tlink.symlink_to(tsv)
    with pytest.raises(ValueError, match="overwrite"):
        rs.restore_tsv(tsv, str(side), str(tlink))
    assert pathlib.Path(tsv).read_text() == tsv_before


def test_chr_prefixed_row_and_unprefixed_twin_are_distinct_legacy_ids(tmp_path):
    """The legacy id embeds the raw Chromosome, so chr1 and 1 never share an id: no collision.
    (The union MAF keeps one spelling per variant, so a twin pair never reaches this script.)"""
    a = maf_row("GENEA", "chr1", 2000000)
    b = maf_row("GENEA", "1", 2000000)
    assert legacy(a) != legacy(b) and legacy(a).startswith("chr1") and legacy(b).startswith("1")
    recs = [(legacy(a), "MAAAAAAAAAAK"), (legacy(b), "MAAAAAAAAAAK")]
    stats, _, side, _ = run_rename(tmp_path, recs, [a, b])
    assert stats["n_collisions"] == 0
    assert [r["chromosome"] for r in read_tsv(side)] == ["chr1", "1"]
