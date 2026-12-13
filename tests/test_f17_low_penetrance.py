"""F-17 (D-18): low-penetrance P/LP terms in CLNSIGCONF count as P/LP submitters.

All CLNSIGCONF strings are synthetic; they follow the shape of ClinVar's GRCh38 VCF (``Term_(N)``, ``|``-separated).
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from lib.genomics import classify_clnsig, is_strong_conflicting  # noqa: E402


@pytest.mark.parametrize(
    ("conf", "expected"),
    [
        # Two low-penetrance P submitters alone now reach the threshold of 2.
        ("Pathogenic,_low_penetrance_(2)|Uncertain_significance_(1)", True),
        ("Likely_pathogenic,_low_penetrance_(2)|Uncertain_significance_(3)", True),
        # Mixed with plain P/LP terms, the counts add up.
        ("Pathogenic_(1)|Pathogenic,_low_penetrance_(1)|Benign_(1)", True),
        ("Likely_pathogenic_(1)|Likely_pathogenic,_low_penetrance_(1)|Likely_benign_(2)", True),
        # The underscore before the count stays optional.
        ("Pathogenic,_low_penetrance(1)|Likely_pathogenic,_low_penetrance(1)", True),
        # Still needs P/LP >= 2 and P/LP >= B/LB.
        ("Pathogenic,_low_penetrance_(1)|Uncertain_significance_(5)", False),
        ("Pathogenic,_low_penetrance_(2)|Benign_(2)|Likely_benign_(1)", False),
    ],
)
def test_low_penetrance_conflicting_terms_count(conf: str, expected: bool) -> None:
    assert is_strong_conflicting({"clnsigconf": conf}) is expected


def test_low_penetrance_counted_once() -> None:
    # One low-penetrance submitter is one P/LP count, not two (no double match on the inner 'Pathogenic').
    assert is_strong_conflicting({"clnsigconf": "Pathogenic,_low_penetrance_(1)|Benign_(1)"}) is False
    assert is_strong_conflicting({"clnsigconf": "Pathogenic,_low_penetrance_(1)|Pathogenic_(1)|Benign_(2)"}) is True


def test_matches_clnsig_low_penetrance_handling() -> None:
    # CLNSIG already treats low-penetrance terms as P/LP; CLNSIGCONF now agrees.
    assert classify_clnsig("Pathogenic,_low_penetrance") == "PLP"
    assert classify_clnsig("Likely_pathogenic,_low_penetrance") == "PLP"
    assert (
        classify_clnsig(
            "Conflicting_classifications_of_pathogenicity",
            "Likely_pathogenic,_low_penetrance_(2)|Uncertain_significance_(1)",
        )
        == "CONFLICTING_PLP"
    )
