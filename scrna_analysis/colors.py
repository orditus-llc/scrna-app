"""The app's colors, for the exported .h5ad (so other tools show the same colors as the app).

The page colors groups with CELLxGENE Explorer's scheme: d3's `interpolateRainbow` at i / n for
group i of n (app/srcts/lib/clusterColors.ts). This is a port of d3-scale-chromatic 3.1.0's
`interpolateRainbow` and d3-color's cubehelix-to-RGB conversion, checked against d3's own output
(tests/fixtures/colors/d3_rainbow.json, made by scripts/make_color_answers.mjs). The rules for cell
types and reviewed labels mirror the page's (a label takes its first cluster's color; Unknown and
"Not reviewed" are grey).
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping

GREY = "#a1a1aa"  # Unknown / Unresolved / Not reviewed (the page's UNRESOLVED_COLOR / NOT_REVIEWED_COLOR)

# d3-color's cubehelix constants.
_A, _B, _C, _D, _E = -0.14861, 1.78277, -0.29227, -0.90649, 1.97294


def interpolate_rainbow(t: float) -> str:
    """d3's interpolateRainbow(t) as a hex color."""
    if t < 0 or t > 1:
        t -= math.floor(t)
    ts = abs(t - 0.5)
    h = (360 * t - 100 + 120) * math.pi / 180
    s, l = 1.5 - 1.5 * ts, 0.8 - 0.9 * ts
    a = s * l * (1 - l)
    cos_h, sin_h = math.cos(h), math.sin(h)
    rgb = (255 * (l + a * (_A * cos_h + _B * sin_h)),
           255 * (l + a * (_C * cos_h + _D * sin_h)),
           255 * (l + a * (_E * cos_h)))
    # d3 rounds half away from zero (JavaScript's Math.round rounds halves up) and clamps to 0-255.
    return "#" + "".join(f"{max(0, min(255, math.floor(v + 0.5))):02x}" for v in rgb)


def group_colors(names: Iterable[str]) -> dict[str, str]:
    """Each group's color, i / n along the rainbow, in the given order (the page's clusterColors)."""
    names = [str(n) for n in names]
    return {name: interpolate_rainbow(i / len(names)) for i, name in enumerate(names)}


def label_colors(cluster_label: Mapping[str, str], cluster_order: Iterable[str], cluster_colors: Mapping[str, str],
                 grey_labels: Iterable[str] = ()) -> dict[str, str]:
    """A label per cluster -> a color per label: each label takes the color of its first cluster (in
    cluster order); `grey_labels` (e.g. Unknown, Not reviewed) are grey."""
    grey = set(grey_labels)
    out: dict[str, str] = {}
    for cluster in cluster_order:
        label = cluster_label.get(str(cluster))
        if label is not None and label not in out:
            out[label] = GREY if label in grey else cluster_colors[str(cluster)]
    for label in grey:
        out.setdefault(label, GREY)
    return out


def colors_for_categories(categories: Iterable[str], colors: Mapping[str, str]) -> list[str]:
    """Scanpy's convention (`uns["<column>_colors"]`): one color per category, in category order."""
    return [colors.get(str(c), GREY) for c in categories]
