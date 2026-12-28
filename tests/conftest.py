"""Shared test setup for tests/.

Every test here reads the tiny real NCBI dump in tests/fixtures/taxdump_mini (nodes.dmp, names.dmp,
merged.dmp) unless it sets PRGR_TAXDUMP_DIR itself, so no test depends on the live tree's dump or
can start a 2.7 GB taxdump load. The selection CLI and the builders now repair retired-id lineages
and map retired ids when they read hits (ncbi_taxdump.LineageRepair), and that reads merged.dmp.

A test that must read the real dump (real deployment records) is marked `live_taxdump`.
select_references' process-wide species-dedup map of retired ids is put back after each test,
because a --hits run points it at its own dump: each test starts with it unloaded.
"""
import os
import sys

import pytest

MINI_TAXDUMP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "taxdump_mini")


def pytest_configure(config):
    config.addinivalue_line(
        "markers", "live_taxdump: the test reads the real NCBI dump, not tests/fixtures/taxdump_mini")


@pytest.fixture(autouse=True)
def _pin_mini_taxdump(request, monkeypatch):
    if request.node.get_closest_marker("live_taxdump") is None:
        monkeypatch.setenv("PRGR_TAXDUMP_DIR", MINI_TAXDUMP)
    S = sys.modules.get("select_references")
    if S is not None and hasattr(S, "_DEDUP_MERGED"):
        monkeypatch.setattr(S, "_DEDUP_MERGED", None)   # reloaded lazily from this test's dump
    yield
