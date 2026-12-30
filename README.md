# debriswatch
# DebrisWatch: orbital close-approach screening

## Problem
Checking every pair of orbiting objects at every moment grows very expensive as the number of objects increases.

## Method
1. Propagate all objects with SGP4.
2. Every 30 s, use a k-d tree to find nearby pairs. The search radius covers closing speeds up to 15.8 km/s.
3. Refine each candidate's time of closest approach numerically.
4. Estimate collision probability with an isotropic Gaussian model (assumed 0.5 km uncertainty, 20 m combined radius).
5. Validate against an all-pairs search at 1 s steps.

## Results (synthetic catalogue, 300 objects, 3 h, 20 km threshold)
| Measure | Value |
|---|---|
| Events from fast screening | 159 |
| Events from brute force | 159 |
| Recall / precision | 99.37% / 99.37% |
| Screening / brute-force time | 0.9 s / 12.4 s |

| Median difference from SGP4 (km) | 1 h | 3 h | 6 h |
|---|---|---|---|
| two-body | 42.68 | 106.59 | 207.73 |
| two-body + J2 | 0.09 | 0.21 | 0.4 |

Including J2 (Earth's equatorial bulge) removes most of the two-body difference.

## Run
```bash
pip install -r requirements.txt
python debris.py                 # synthetic catalogue
python debris.py catalogue.tle   # first 300 objects of a TLE file, e.g. from CelesTrak
python test_debris.py
```
Then open `index.html`.
<img width="1280" height="894" alt="image" src="https://github.com/user-attachments/assets/15aac0ed-30d4-49bd-9696-a4ad5a668aeb" />


## Limitations
- The default objects are synthetic, not real debris.
- Accuracy is agreement with a brute-force search and with SGP4, not with tracking measurements.
- The uncertainty is assumed, so collision probabilities are illustrative. Not for operational use.
- Timings depend on the computer.


https://github.com/user-attachments/assets/39300bd0-865b-435c-8223-1783b70de915

