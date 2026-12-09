import pytest

from staggered_field import materials


@pytest.mark.parametrize("name", ["ising_db.yaml", "benchmarks.yaml"])
def test_file_validates(name):
    doc = materials.load(name)
    assert doc["entries"]


def test_ids_unique_across_files():
    ids = [e["id"] for n in ("ising_db.yaml", "benchmarks.yaml")
           for e in materials.load(n)["entries"]]
    assert len(ids) == len(set(ids))


def test_ucsc_materials_present():
    ids = {e["id"] for e in materials.load()["entries"] if "ucsc" in e["roles"]}
    assert {"DAG", "CoF2"} <= ids


def test_validator_catches_missing_source(tmp_path, monkeypatch):
    bad = tmp_path / "bad.yaml"
    bad.write_text("""
entries:
  - id: X
    formula: X
    family: test
    magnetic_ion: X
    roles: [candidate]
    ising: {kind: uniaxial, detail: d, source: null}
    T_N_K: {value: 3.0, source: null}
    structure: {magndata: [0.110]}
    measurements: []
    altermagnet_literature: {status: unchecked}
    status: draft
""")
    monkeypatch.setattr(materials, "DATA_DIR", tmp_path)
    with pytest.raises(materials.SchemaError) as err:
        materials.load("bad.yaml")
    msg = str(err.value)
    assert "ising claim needs a source" in msg
    assert "T_N_K.value needs a source" in msg
    assert "must be a quoted string" in msg  # unquoted 0.110 would become 0.11
