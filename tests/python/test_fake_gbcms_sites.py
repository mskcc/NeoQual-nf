"""The fake GBCMS mirrors real GBCMS 1.2.x on a site row whose last field is empty (real: segfault,
rc 139, plan G7), so a fixture or writer regression fails the containerless tests too."""
import importlib.util
import pathlib

import pytest

FX = pathlib.Path(__file__).parent.parent / "fixtures" / "multisample"
_spec = importlib.util.spec_from_file_location("fake_gbcms", FX / "fake_gbcms.py")
fake = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(fake)


def test_committed_site_list_is_read():
    variants, _ = fake.read_variants(str(FX / "gbcms_sites.maf"))
    assert len(variants) == 6


def test_empty_last_field_exits_139(tmp_path):
    lines = (FX / "gbcms_sites.maf").read_text().split("\n")
    bad = tmp_path / "sites.maf"
    # drop the gbcms_pad column: the last field is then n_alt_count; blank it on one row
    rows = [ln.split("\t")[:-1] for ln in lines if ln]
    rows[2][-1] = ""
    bad.write_text("\n".join("\t".join(r) for r in rows) + "\n")
    with pytest.raises(SystemExit) as e:
        fake.read_variants(str(bad))
    assert e.value.code == 139
