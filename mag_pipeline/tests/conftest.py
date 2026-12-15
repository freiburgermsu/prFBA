"""Suite-wide: no test reads or fetches gene DNA unless it sets its own store (common.GENE_SEQS_STORE and
common.GENE_DNA_REBUILDS point at /mnt/hot by default; a unit test must never fetch from BV-BRC or resolve
a real run's rebuilt genomes), and no test sees the production step-7/8 lane (runs.lane_state reads
/mnt/hot/magp_s78/lane.status by default) unless it names its own status file. The package under test must be the
one beside these tests (a worktree's suite must not import the live tree's mag_pipeline)."""
import os

import pytest

import mag_pipeline
from mag_pipeline import common as C
from mag_pipeline import runs as RU

_HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
assert os.path.dirname(os.path.abspath(mag_pipeline.__file__)) == _HERE, (
    f"the tests in {_HERE} import mag_pipeline from {mag_pipeline.__file__}: run pytest from that repo's root")


@pytest.fixture(autouse=True)
def _no_gene_dna(monkeypatch):
    monkeypatch.setattr(C, "GENE_SEQS_STORE", "")
    monkeypatch.setattr(C, "GENE_DNA_REBUILDS", "")


@pytest.fixture(autouse=True)
def _no_production_lane(monkeypatch, tmp_path_factory):
    """MAGP_LANE_STATUS '' (reserve off) and a default path that does not exist; a lane test that sets its own
    status file sees its run as live (runs._lane_run_alive True) and no lane.sh process writing it (runs._lane_lists
    []) unless it patches those too."""
    monkeypatch.setenv(RU.LANE_STATUS_ENV, "")
    monkeypatch.delenv(RU.LANE_STEP8_GB_ENV, raising=False)
    monkeypatch.setattr(RU, "LANE_STATUS_DEFAULT", str(tmp_path_factory.getbasetemp() / "no_lane.status"))
    monkeypatch.setattr(RU, "_lane_run_alive", lambda sample: True)
    monkeypatch.setattr(RU, "_lane_lists", lambda status_path: [])


def lane_of(reserve):
    """A runs.lane_state stand-in from a reserve function (status_path=None -> GB) or constant."""
    f = reserve if callable(reserve) else (lambda status_path=None: reserve)

    def state(status_path=None):
        v = f(status_path)
        return {"reserve_gb": v, "lane_run": "S" if v else None, "in_step8": bool(v), "status": "test"}
    return state
