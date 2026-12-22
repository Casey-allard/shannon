# Phase 79 / W4 — independent full-kernel factor audit + additive lattice DP

**Worker:** `c7-pod-s/c7-s-w4` (solve-phase79, tree-6be26c8968d658d3)
**Write scope:** `runs/phase79/pod_s_spectral/w4_factor_audit_lattice/` only.
**Full-kernel MITM/direct counts used; no D-slicing.**

## 0. Bottom line

- Independently reconstructed and verified all current factor witnesses via
  full D rebuild (direct box for n≤12; full MITM7+8 for n15; MITM9+9 n18;
  MITM10+11 n21; product D23163 n24), full hitting all nonzero coefficients,
  rank, and direct sequential stats/EC.
- Additive DP over factors `{3,6,9,12,15,18,21,24}` predicts new additive
  minima for n27,33,36,39,42,45,48; **all requested new lifts verified**.
- Full DP metrics:
  - n27=n21⊕n6: Rphi **`1.2437452145095`**, R2 `.775533797146248`,
    RJ `.562059886740176`, Rfull `−.42000420806012`, E9.265642064457,
    target5.456190130131,Cfull=.006498486846215,Z14.101930717569;
    beats old n27 `1.2465732363406032` by `.002828021831103`.
  - n33=n21⊕n12: Rphi **`1.5059860904577587`**, R2 `.9376453741756512`,
    RJ `.667963434742741`, Rfull `−.612579999428869`, E11.524287390302,
    target6.786221902200,Cfull=.002083633774018,Z25.390649823685;
    beats old min `1.5076336597110167` by `.001647569253258`.
  - n36=n21⊕n15: Rphi **`1.6343827662191321`**, R2 `1.0286144552600995`,
    RJ `.724132708864892`, Rfull `−.743150294196417`, E12.723891873187,
    target7.492624123875,Cfull=.001171495865008,Z34.069945241805;
    beats old min `1.6402974073200598` by `.005914641100928`.
  - n39=n21⊕n18: Rphi **`1.767046513828174`**,
    R2 `1.1245873637016603`, RJ `.787719093361454`,
    Rfull `−.834309866373610`, E13.855093931046,
    target8.158746715308,Cfull=.000659230805422,Z45.716087490474;
    beats old min `1.7808284354017636` by `.013781921573590`.
  - n42=n21²: Rphi **`1.8937956203362845`**, R2 `1.2071580143933698`,
    RJ `.832337734580225`, Rfull `−.936350638277333`,
    E14.990501013702,target8.827345488602,Cfull=.000374097219058,Z61.343234942223;
    beats old min `1.9213594634834674` by `.027563843147183`.
  - n45=n24⊕n21 (also DP min): Rphi **`2.046286283289935`**,
    R2 `1.2884092254820227`, RJ `.913588945668877`,
    Rfull `−.855099427188681`, E15.754748976813,
    target9.277382535608,Cfull=.000219911996309,Z82.312216109063.
  - n48=n21²⊕n6 (DP min): Rphi **`2.1906430246776423`**,
    R2 `1.3791128043429328`, RJ `.978228754030289`,
    Rfull `−.888179527198787`, E16.760892571308,
    target9.869862874432,Cfull=.000125691087574,Z110.449032027191.
- **No Rphi≤0/counterexample; all additive lifts positive; no finite-only
  Θ(C7) claim.**

## 1. Factor witnesses verified (full-kernel)

| factor | n | D | rank | hitting bad | Rphi | R2 | RJ | Rfull | Z | Cfull |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| line L3 | 3 | 3 | 1 | 0/6 | .152490662954 | .081251211089 | .081251211089 | .081251211089 | 1.341830377654 | .587847182779 |
| n6min | 6 | 11 | 2 | 0/48 | .296847404341 | .171954789950 | .145891019450 | .048171111079 | 1.800508762396 | .335985089360 |
| n9C1 | 9 | 41 | 3 | 0/342 | .429682791149 | .261451487651 | .202629573138 | −.047144442521 | 2.415977352616 | .189889019428 |
| n12current | 12 | 153 | 4 | 0/2400 | .559088280290 | .334066366979 | .251794567453 | −.144404680290 | 3.241831803465 | .111068502502 |
| n15final | 15 | 563 | 5 | 0/16806 | .687484956051 | .425035448063 | .307963841575 | −.274974975058 | 4.349988393135 | .060568737339 |
| n18new | 18 | 2069 | 6 | 0/117648 | .820148703660 | .521008356505 | .371550226071 | −.366134547235 | 5.836946568354 | .034083583811 |
| n21current | 21 | 7721 | 7 | 0/823542 | .946897810168 | .603579007197 | .416168867292 | −.468175319139 | 7.832192218161 | .019341592981 |
| n24current | 24 | 23163 | 8 | 0/5764800 | 1.099388473122 | .684830218285 | .497420078379 | −.386924108050 | 10.509473441956 | .011369900945 |

- n21 witness rows K21 (D7721) are in `outputs/01_factor_lattice_audit.json`
  (`factors.n21_current.K`); n24=K21 padded3 zeros + line row
  `[0^21|1,2,3]` in `factors.n24_current.K`.
- n24 matches additive n21+n3 (Rphi difference~1.7e−14; R2 additive
  .603579007197+.081251211089=.684830218285; Z product
  10.509473441956; E,target,Cfull additivity all verified in JSON).
- All ranks/hitting counts checked over all nonzero coefficient vectors
  (up to5,764,800 for n24); full direct D stats for each factor; MITM split
  sizes 7+8? (n15 7+8=15),9+9(n18),10+11(n21); n24 D direct product
  7721×3=23163.
- Minor float differences vs lead/older outputs are ≤~1e−13 roundoff
  (e.g. n21 Rphi .9468978101681422 vs lead .9468978101681191).

## 2. Additive DP / old minima comparison

DP over best known factor per allowed length {3,6,9,12,15,18,21,24};
recurrence Rphi/R2/RJ/Rfull/E/target additive, Cfull/Z multiplicative.
Minimizing Rphi yields decompositions:
n27 [n21,n6], n33 [n21,n12], n36 [n21,n15], n39 [n21,n18],
n42 [n21,n21], n45 [n21,n21,n3] (same Rphi as n24+n21),
n48 [n21,n21,n6] (same as n21+n27).

| n | DP Rphi | old reported min | delta |
|---:|---:|---:|---:|
| 27 | **1.243745214510** | 1.246573236341 | −.002828021831 |
| 33 | **1.505986090458** | 1.507633659711 | −.001647569253 |
| 36 | **1.634382766219** | 1.640297407320 | −.005914641101 |
| 39 | **1.767046513828** | 1.780828435402 | −.013781921574 |
| 42 | **1.893795620336** | 1.921359463483 | −.027563843147 |
| 45 | **2.046286283290** | — | new DP min |
| 48 | **2.190643024678** | — | new DP min |

All arithmetic matches lead predictions within~1e−13. Factor alternatives at
each length were checked/lower per-length witnesses are the ones above;
DP no Rphi≤0; no finite-only Θ(C7) claim.

## 3. Files / timings

- Wall7.57s total (MITM/witness build and full checks; D24 stats~1.3s).
- [scripts/01_factor_lattice_audit.py](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase79/pod_s_spectral/w4_factor_audit_lattice/scripts/01_factor_lattice_audit.py>)
- [outputs/01_factor_lattice_audit.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase79/pod_s_spectral/w4_factor_audit_lattice/outputs/01_factor_lattice_audit.json>)
- [submission.md](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase79/pod_s_spectral/w4_factor_audit_lattice/submission.md>)
- [submission.json](</Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase79/pod_s_spectral/w4_factor_audit_lattice/submission.json>)

All prior dirs read-only; no git/installs/pycache/protected paths.
