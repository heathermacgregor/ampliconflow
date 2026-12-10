"""A fungal run must not be filed as 16S because a bacterial primer matched."""

from ampliconflow.models import TargetGene
from ampliconflow.pipeline import resolve_marker


def test_positive_identity_call_names_the_marker():
    assert resolve_marker(identity_call="ITS", identity_marker="ITS", primer_passed=True,
                          primer_marker="16S", identity_reference_used=True) is TargetGene.ITS


def test_failed_identity_call_does_not_default_to_16s():
    """The PRJEB73799 case: ITS alignment failed, a 16S primer matched anyway."""
    assert resolve_marker(identity_call="not_ITS", identity_marker="ITS", primer_passed=True,
                          primer_marker="16S", identity_reference_used=True) is None


def test_primer_evidence_is_used_when_no_reference_ran():
    assert resolve_marker(identity_call=None, identity_marker=None, primer_passed=True,
                          primer_marker="16S", identity_reference_used=False) is TargetGene.RRNA_16S


def test_no_evidence_means_no_marker():
    assert resolve_marker(identity_call=None, identity_marker=None, primer_passed=False,
                          primer_marker="16S", identity_reference_used=False) is None
