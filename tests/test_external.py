"""amcheck and spinspg give the same labels as our checker on synthetic structures."""
import pytest

pytest.importorskip("amcheck")
pytest.importorskip("spinspg")

from staggered_field.altermagnet import ALTERMAGNET, CONVENTIONAL, classify_altermagnet  # noqa: E402
from staggered_field.external import amcheck_labels, spinspg_labels  # noqa: E402
from staggered_field.ingest.mcif import read_mcif  # noqa: E402
from test_ingest import mcif_text  # noqa: E402


@pytest.mark.parametrize("name, args, expected", [
    ("rutile", dict(bns="136.499", parent_it=136, cell=(4.69, 4.69, 3.17, 90, 90, 90),
                    sites=[("Co1", "Co", (0, 0, 0)), ("F1", "F", (0.303, 0.303, 0))],
                    moments={"Co1": (0, 0, 2.6)}), ALTERMAGNET),
    ("chain", dict(bns="1.3", parent_it=1, cell=(4, 3, 3, 90, 90, 90), sites=[("Fe1", "Fe", (0, 0, 0))],
                   moments={"Fe1": (0, 0, 1)}, ops=["x,y,z,+1"],
                   centering=("x,y,z,+1", "x+1/2,y,z,-1"), k="[1/2 0 0]"), CONVENTIONAL),
])
def test_three_checks_agree(tmp_path, name, args, expected):
    p = tmp_path / f"{name}.mcif"
    p.write_text(mcif_text(**args))
    ms = read_mcif(p)
    assert classify_altermagnet(ms).label == expected
    assert amcheck_labels(ms) == [expected]
    assert spinspg_labels(ms) == [expected]
