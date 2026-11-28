"""DNA ladder presets, in base pairs, largest (slowest, top of gel) first.

⚠️ Always check these against the datasheet of the exact ladder you loaded.
Manufacturers sell several products with similar names but different bands.
You can also type your own list in the app.
"""

LADDERS: dict[str, list[int]] = {
    # NEB 1 kb DNA Ladder (N3232)
    "NEB 1 kb": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500],
    # Thermo Scientific GeneRuler 1 kb DNA Ladder (SM0311)
    "GeneRuler 1 kb": [10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750, 500, 250],
    # NEB 100 bp DNA Ladder (N3231)
    "NEB 100 bp": [1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
}
