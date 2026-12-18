"""NMR nuclear isotope properties and EFG-to-Cq conversion utilities.

Data sourced from `@ccp-nc/crystvis-js` (Pyykkö quadrupole moments & IUPAC NMR tables),
matching MagresView 2 and Soprano so Cq values are consistent across the CCP-NC stack.
"""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any

# Cq [MHz] = EFG_AU_MB_TO_MHZ * Q [mb] * Vzz [a.u.]
# Derived from (e * 1e-31 * a_u_efg / h) * 1e-6, matching crystvis-js / MagresView 2.
EFG_AU_MB_TO_MHZ: float = 0.23496477815245767

_DATA_FILE = Path(__file__).with_name('nmr_isotopes.json')


@lru_cache(maxsize=1)
def load_nmr_isotope_data() -> dict[str, Any]:
    """Load the full element -> isotope property table."""
    with _DATA_FILE.open('r', encoding='utf-8') as fh:
        return json.load(fh)


def default_quadrupolar_isotope(element: str) -> tuple[str, float] | None:
    """Return `(isotope_label, Q_mb)` for the default quadrupolar (I > 1/2) NMR
    isotope of `element` (e.g. `('17O', -25.58)`, `('2H', 2.86)`), or `None` if
    the element has no stable quadrupolar NMR isotope."""
    data = load_nmr_isotope_data().get(element)
    if not data:
        return None
    iso_key = data.get('maxiso_Q')
    if not iso_key:
        return None
    iso = data.get('isotopes', {}).get(str(iso_key))
    if not iso:
        return None
    q_mb = iso.get('Q')
    if q_mb is None or q_mb == 0:
        return None
    return f'{iso_key}{element}', float(q_mb)


def compute_default_cq_mhz(
    element: str, vzz_au: float | None
) -> tuple[float, str] | None:
    """Compute `(Cq_MHz, isotope_label)` from Vzz in atomic units using the
    element's default quadrupolar NMR isotope. Returns `None` if `vzz_au` is
    `None` or the element has no default quadrupolar isotope."""
    if vzz_au is None:
        return None
    iso_info = default_quadrupolar_isotope(element)
    if iso_info is None:
        return None
    isotope_label, q_mb = iso_info
    cq_mhz = EFG_AU_MB_TO_MHZ * q_mb * float(vzz_au)
    return cq_mhz, isotope_label
