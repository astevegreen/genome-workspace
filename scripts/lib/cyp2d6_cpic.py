"""CYP2D6 allele activity values, copied from CPIC's allele functionality table.

Source: PharmCAT 3.4.0's bundled CYP2D6 phenotype table (`org/pharmgkb/pharmcat/phenotype/CYP2D6.json` inside
`pharmcat.jar`, data version 2026-07-13-11-40), whose `namedAlleles[].activityValue` is CPIC's CYP2D6 allele
functionality table. Copied by hand on CYP2D6_AV_RETRIEVED; edit only by re-copying from a newer release.

Scope: every allele the CYP2D6 caller (Cyrius) can report that has a numeric CPIC activity value. Alleles CPIC lists
as uncertain or unknown function (no activity value) are left out on purpose, so a diplotype carrying one scores as
indeterminate rather than as a guessed value.
"""

from __future__ import annotations

CYP2D6_AV_SOURCE = "PharmCAT 3.4.0 bundled CYP2D6.json (CPIC allele functionality, data version 2026-07-13)"
CYP2D6_AV_RETRIEVED = "2026-12-12"

CYP2D6_ALLELE_AV: dict[str, float] = {
    # Normal function (1.0)
    "*1": 1.0, "*2": 1.0, "*27": 1.0, "*33": 1.0, "*34": 1.0, "*35": 1.0,
    "*39": 1.0, "*45": 1.0, "*46": 1.0, "*48": 1.0, "*53": 1.0,
    # Decreased function (0.5)
    "*14": 0.5, "*17": 0.5, "*29": 0.5, "*49": 0.5, "*50": 0.5, "*54": 0.5, "*55": 0.5, "*59": 0.5,
    # Decreased function (0.25)
    "*9": 0.25, "*10": 0.25, "*32": 0.25, "*41": 0.25, "*52": 0.25, "*91": 0.25, "*109": 0.25,
    "*119": 0.25, "*132": 0.25,
    # No function (0.0)
    "*3": 0.0, "*4": 0.0, "*5": 0.0, "*6": 0.0, "*7": 0.0, "*8": 0.0, "*11": 0.0, "*12": 0.0,
    "*13": 0.0, "*15": 0.0, "*18": 0.0, "*19": 0.0, "*20": 0.0, "*21": 0.0, "*31": 0.0, "*36": 0.0,
    "*38": 0.0, "*40": 0.0, "*42": 0.0, "*44": 0.0, "*47": 0.0, "*51": 0.0, "*56": 0.0, "*60": 0.0,
    "*62": 0.0, "*68": 0.0, "*69": 0.0, "*81": 0.0, "*92": 0.0, "*96": 0.0, "*99": 0.0, "*100": 0.0,
    "*101": 0.0, "*114": 0.0, "*120": 0.0, "*124": 0.0, "*129": 0.0,
    # Legacy name: PharmVar retired *57 into *36 (as *36.005, no function); CPIC's table no longer lists it, but
    # Cyrius still reports "*57", so it keeps *36's value.
    "*57": 0.0,
}

CYP2D6_AV_LABEL = f"CPIC allele function (retrieved {CYP2D6_AV_RETRIEVED})"
