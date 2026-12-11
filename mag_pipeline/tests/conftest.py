"""Suite-wide: no test reads or fetches gene DNA unless it sets its own store (common.GENE_SEQS_STORE and
common.GENE_DNA_REBUILDS point at /mnt/hot by default; a unit test must never fetch from BV-BRC or resolve
a real run's rebuilt genomes)."""
import pytest

from mag_pipeline import common as C


@pytest.fixture(autouse=True)
def _no_gene_dna(monkeypatch):
    monkeypatch.setattr(C, "GENE_SEQS_STORE", "")
    monkeypatch.setattr(C, "GENE_DNA_REBUILDS", "")
