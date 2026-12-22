# c7-e-w5 — Phase 86 independent PTC audit of n12 D153 baseline and peer candidates

**Member:** `c7-e-w5` (Pod E `pod_e_entropy`), Phase 86, timeline `tree-6be26c8968d658d3`.
**Final status: PASS** — baseline 38/38 checks pass (0 failed); baseline n33 propagation dry-run 35/35 checks, 0 failed; candidate snapshot `052129`: 871 distinct n12 RREFs (871 rank-4 audited), 161 exact baseline ties, 0 strictly lower, 0 invalid near/lower; new best found: **False**.
**Write scope:** only `runs/phase86/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0 (main, Oct  9 2026, 11:16:41) [Clang 21.0.0 (clang-2100.3.34.2)]; numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. Rφ remains positive, R2 remains positive. Finite ordered-code audits only: no global optimality proof, no all-n positivity proof, no Θ(C7) claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| n12 D153 baseline (brief canonical RREF, pivots [0,1,2,3]) | **PASS** — rank 4, exact RREF, exhaustive hitting bad **0/2400** by two independent enumerations, D **153** (three MITM splits + direct 3^12 agree, set-equal), float Rφ `0.5590882802896155`, Decimal100 Rφ `0.559088280289615205663072590188940904292717382151822745416283411446101368182433957127978878894782636`, R2 `0.3340663669789654` > 0 |
| Candidate/new best from w1/w2/w3/pod-e outputs | **No strictly lower candidate in snapshot; near-band rank-4 candidates are exact baseline ties or higher** — distinct RREFs 871 (rank-4 871, non-rank-4 intermediates 0), near-band 190, ties 161, near-higher 29, lower 0, invalid 0 |
| n33 = n21 D7721 ⊕ n12 propagation | **Not triggered (no lower candidate); baseline propagation dry-run audited: n33 Rφ = Rφ21 + Rφ12 reproduces current record** |
| Rφ ≤ 0 or negative R2 anywhere? | **No.** Baseline Rφ>0, R2>0; audited near-band ties inherit the same positive Rφ/R2; no lower candidate found. |

## 1. Baseline audit — `outputs/ptc_phase86_baseline_audit.json`, log `outputs/01_baseline_audit.log`

Method (own implementation in `scripts/audit_lib.py`):
- `rref_mod7` / rank / pivots over F7; brief matrix verified already exact RREF (`K == RREF(K)`).
- Hitting: exhaustive enumeration of all `7^4 = 2401` coefficient words tested two independent ways — (A) vectorized base-7 digits in numpy, (B) pure-Python odometer incrementally adding rows; both give bad **0/2400** nonzero (0 including zero).
- `D = {d ∈ {-1,0,1}^12 : K d^T ≡ 0 mod 7}` (zero included): exact MITM syndrome matching with splits (6,6), (5,7), (7,5) — all three sets equal; plus brute scan of all `3^12 = 531,441` box vectors — identical set. Validity: all rows in box, syndrome zero, unique. SHA-256 lex digest `bb8cc754f404c4866ca0a02f4eb6b70dfd2a6e7401ccbbc31f74b2e71f63175d`.
- Metrics: sequential prefix trie with `p(d) ∝ u^wt(d)`, `u=1/(2cos(π/7))`; `phi(C)` two-valued extremizer in float64 and Decimal (own Machin π + Taylor cos and own Decimal `phi`); computed at precisions 100, 120, 180; `HminusL = ln Z` identity verified to <1e−170.

Baseline exact values (float64 / 100-digit Decimal / 180-digit Decimal):

| quantity | value |
|---|---|
| Rφ | `0.5590882802896155` / `0.559088280289615205663072590188940904292717382151822745416283411446101368182433957127978878894782636` / `0.55908828028961520566307259018894090429271738215182274541628341144610136818243395712797887889478262851309354661480792857122872515821041729895872860001911609302312461664106715341427` |
| R2 | `0.3340663669789654` / `0.334066366978965084828095065346015914409521362274986382485806866764185022175850082056033869470732872` / `0.33406636697896508482809506534601591440952136227498638248580686676418502217585008205603386947073286962634644041619637912498671917438294553711126355121061448998682641387083195878762` |
| R_J | `0.2517945674526465` / `0.251794567452647570041634318103863894010816005524718623369635308453843059984943287188065528842495724` / `0.25179456745264757004163431810386389401081600552471862336963530845384305998494328718806552884249577604029966791033282265901832765719220432434226859965034528344473177793692865932679` |
| R_full | `-0.14440468029020392` / `-0.144404680290203882185296097222076819700675965628619798787723684166541654657437971203722799822910470` / `-0.14440468029020388218529609722207681970067596562861979878772368416654165465743797120372279982291045777163256615270058154068004764862818112383577806400337764989396463388744935209512` |
| H−L | `1.176138541481809` / `1.176138541481808764265256877485563951333885878176616429529778055116336692560423889390074074130206879` / `1.17613854148180876426525687748556395133388587817661642952977805511633669256042388939007407413020686555971812776889500687025299774894816060220480566216195519415746775632171531925601` |
| Ea | `4.029036883450888` / `4.029036883450887633830705052672430147220808873052307695151609878574340701658878755493587868512116756` / `4.02903688345088763383070505267243014722080887305230769515160987857434070165887875549358786851211675739878207653645416588155682025838951261712785871130190888501917572630602526905822` |
| target | `2.3725491578988067` / `2.372549157898806814555366787367824610071129318417654109270127978386558540363224091384023038987329352` / `2.37254915789880681455536678736782461007112931841765410927012797838655854036322409138402303898732935309982723070789537567538390811390422540421624852835226595507808204858933700600199` |
| Z | `3.241831803464918` / `3.241831803464917607854822594353183732350978658331827305980591552789345934227889396310879558476419087` / `3.24183180346491760785482259435318373235097865833182730598059155278934593422788939631087955847641910403247714554235613770926319179236763251447436744607126351685537629930777531114497` |
| C_full | `0.1077281367683894` / `0.1077281367683893904074248906132270682783713125827829011153645588547604890886242047806947557966359891` / `0.107728136768389390407424890613227068278371312582782901115364558854760489088624204780694755796635987679223531604654929146948731651665716002554195757255143951556998318032312027033859` |
| D / hitting | **153** / bad **0/2400** nonzero (total 2401) |
| rank, pivots | `4`, `[0, 1, 2, 3]`; is RREF: True |

Baseline weight histogram (exact): `{"0": 1, "3": 2, "4": 4, "5": 8, "6": 8, "7": 20, "8": 30, "9": 32, "10": 32, "11": 14, "12": 2}`.

All 38 baseline checks pass (0 failed). The Decimal100 metrics match the prior Phase79 w5 record strings exactly; Decimal120/180 are precision-stable (`|Rφ100−Rφ180| < 1e−95`).

## 2. Candidate poll — `outputs/ptc_phase86_candidates_audit.json`, `outputs/ptc_phase86_candidate_inventory.json`

Snapshot `052129` at 2026-12-22T10:21:57Z; peer files observed: **90**; raw n12 matrix occurrences: 1047; distinct RREFs: **871**; rank-4 audited: **871**; non-rank-4 intermediate/gauge matrices skipped: 0.

- Near-band (float Rφ ≤ baseline + 2e−3): **190**, each Decimal120 audited.
- Exact baseline ties (equal at Decimal120): **161**.
- Strictly lower (Decimal120): **0**.
- Near-band but higher: **29**.
- Invalid near/lower (hitting bad≠0, D invalid, or rank≠4 candidate): **0**.

### Near-band ties (top, all exact ties at Decimal120)

| sha16 | rank | pivots | D | float Rφ | reported min | n provenance |
|---|---|---|---|---|---|---|
| `a466f72773c8d8e7` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | None | 1 |
| `5956ddd6302d82de` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | None | 1 |
| `7b626375c64ed579` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `21e8a3a9ab51cb0e` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `5bdebfca3acac942` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `71f5eb572b9b61cb` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `2941b3e96087c1e3` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `04b1d1f820687fdc` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `4096dd8d710a8920` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `4087d0cb038c6da6` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `2673a9d5d0a4090d` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `ffee8d601d6197e1` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896151 | 0.5590882802896151 | 1 |
| `ad596ec79e013ec0` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | 0.5590882802896155 | 35 |
| `9d1f86c26852b75d` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 7 |
| `cf75313e57055fbc` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 3 |
| `660e0a535680f8f0` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `bc5abaf2877f4556` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 2 |
| `e84098f3f112fc97` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 2 |
| `1421ee4fdd581441` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `20ba7059c5ee1227` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `6c6a660c40d70c03` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `9b5deb17ae1d4974` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `9e4dc45d55fe0333` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `4e06513de235e9de` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `77efe3e9a8f709a4` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `62791f6f893334a5` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `96cc7ff051b5265e` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `b7fde31b65fdbc6f` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `31070c7db6227c49` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 3 |
| `f945159f13d701f6` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `d1e056dc05ed98dd` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `76ea4879bfb95c0b` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `8128f1976254a7a9` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `b4f09da51cca1bfb` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `d78828d7bba033ca` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `a9d14987616c039d` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 3 |
| `84f64b4487efabb9` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `b999358e67d07351` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `672c4f1e2838a19d` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |
| `fb1aaceb84813b72` | 4 | [0, 1, 2, 3] | 153 | 0.5590882802896155 | None | 1 |

### Near-band but strictly worse

- `d8dfe08cb0ae9fe9` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.5590890781859117 Decimal Rφ `0.55908907818591139398324535223537541759395493187924604842340355374827551652232301020091618210032060997918502940889100199` Δfloat `7.978962961452396e-07`
- `a0105250afdce149` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.559089078185913 Decimal Rφ `0.55908907818591139398324535223537541759395493187924604842340355374827551652232301020091618210032060997918502940889100199` Δfloat `7.978962974775072e-07`
- `b6a5c34dd855fa23` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.559089078185913 Decimal Rφ `0.55908907818591139398324535223537541759395493187924604842340355374827551652232301020091618210032060997918502940889100200` Δfloat `7.978962974775072e-07`
- `fd1deb4eb48f4842` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.559089078185913 Decimal Rφ `0.55908907818591139398324535223537541759395493187924604842340355374827551652232301020091618210032060997918502940889100199` Δfloat `7.978962974775072e-07`
- `75813162acd3fe9c` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.5590895924578927 Decimal Rφ `0.55908959245789253441536520175452580390389205689057063058022882469483757054907558297948399209508806386417334918470217902` Δfloat `1.3121682771455312e-06`
- `d7a89f8adf0bbdce` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.5590895924578931 Decimal Rφ `0.55908959245789253441536520175452580390389205689057063058022882469483757054907558297948399209508806386417334918470217902` Δfloat `1.3121682775896204e-06`
- `07036435daa3d364` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.5590895924578931 Decimal Rφ `0.55908959245789253441536520175452580390389205689057063058022882469483757054907558297948399209508806386417334918470217903` Δfloat `1.3121682775896204e-06`
- `77a3535139d2ca68` rank 4 pivots [0, 1, 2, 4] D 153 float Rφ 0.5598566902528179 Decimal Rφ `0.55985669025281730860672971548038129495119301342453970848838370350793258980274709560748715461610949185319302422128208687` Δfloat `0.0007684099632023766`
- `763777e346dd3178` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.5598566902528193 Decimal Rφ `0.55985669025281730860672971548038129495119301342453970848838370350793258980274709560748715461610949185319302422128208687` Δfloat `0.0007684099632037089`
- `486ca3a27b8eeca5` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.5598574881491136 Decimal Rφ `0.55985748814911349692690247752681580825243056315196301149550384581010673814263614868042445782164747331928450701536516042` Δfloat `0.0007692078594980778`
- `78e29a0a921dad62` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.5598580024210951 Decimal Rφ `0.55985800242109463735902232704596619456236768816328759365232911675666879216938872145899226781641492720427282679117633746` Δfloat `0.0007697221314795222`
- `1d4ca8152d10028b` rank 4 pivots [0, 1, 2, 3] D 153 float Rφ 0.559858002421096 Decimal Rφ `0.55985800242109463735902232704596619456236768816328759365232911675666879216938872145899226781641492720427282679117633746` Δfloat `0.0007697221314804104`
- `6ae05dfe757d61e0` rank 4 pivots [0, 1, 2, 4] D 153 float Rφ 0.5598855773501303 Decimal Rφ `0.55988557735013021390686693768972525335244401426277341849677409341295970318717389096478526533912046198224638735533069401` Δfloat `0.00079729706051479`
- `0e173a38610e95c8` rank 4 pivots [0, 1, 2, 5] D 153 float Rφ 0.5598855773501308 Decimal Rφ `0.55988557735013021390686693768972525335244401426277341849677409341295970318717389096478526533912046198224638735533069402` Δfloat `0.0007972970605152341`
- `a3f063d08ff59dec` rank 4 pivots [0, 1, 2, 5] D 153 float Rφ 0.5598863841714814 Decimal Rφ `0.55988638417148106087183046564147770436675472505210769525894497810486836795736170097702486044137131601502200293152443176` Δfloat `0.0007981038818658526`
- `cf62009dcc1e91cb` rank 4 pivots [0, 1, 2, 7] D 153 float Rφ 0.5598863841714814 Decimal Rφ `0.55988638417148106087183046564147770436675472505210769525894497810486836795736170097702486044137131601502200293152443178` Δfloat `0.0007981038818658526`
- `9e08f717362e7512` rank 4 pivots [0, 1, 2, 5] D 153 float Rφ 0.5598863841714818 Decimal Rφ `0.55988638417148106087183046564147770436675472505210769525894497810486836795736170097702486044137131601502200293152443176` Δfloat `0.0007981038818662967`
- `5628165772de6db6` rank 4 pivots [0, 1, 2, 4] D 153 float Rφ 0.5598863841714818 Decimal Rφ `0.55988638417148106087183046564147770436675472505210769525894497810486836795736170097702486044137131601502200293152443178` Δfloat `0.0007981038818662967`
- `a0a1ce9949d65690` rank 4 pivots [0, 1, 2, 4] D 153 float Rφ 0.5598871820677775 Decimal Rφ `0.55988718206777724919200322768791221766799227477953099826606512040704251629725075404996216364690929748111348572560750531` Δfloat `0.0007989017781619978`
- `aed923abe7e14eaa` rank 4 pivots [0, 1, 2, 6] D 153 float Rφ 0.559887182067778 Decimal Rφ `0.55988718206777724919200322768791221766799227477953099826606512040704251629725075404996216364690929748111348572560750531` Δfloat `0.0007989017781624419`

Worse-than-band codes are listed in the inventory with float metrics only (not Decimal-audited); they cannot beat the baseline since their float Rφ exceeds it by >2e−3.

### Precision-convergence diagnostic for a peer extreme-precision flag

w1's pair-replacement smoke audit flagged one candidate (`84a98fd2d1e7a67e`, rank 4, D 153) as `strictly_lower_than_baseline` by one unit in the last place at extreme Decimal precision. Independent re-evaluation shows this is Decimal rounding noise, not an improvement: the Rφ difference versus baseline changes sign and scales with working precision (`{"60": 0.0, "80": 0.0, "100": -2e-99, "120": -1e-119, "140": 2e-139, "160": 0.0, "180": 0.0, "200": 0.0, "220": -1e-219, "240": -3e-239}`), and all per-level trie contributions at precision 220 agree to ≤2e−220. Its D set differs from baseline but has the identical weight histogram. Our Decimal120 classification is **exact baseline tie**. See `outputs/ptc_phase86_near_tie_diagnostic.json`.

Peer files observed in this snapshot:

- `members/c7-e-w1/README.md` (6512 bytes, mtime 2026-12-22T10:21:11Z)
- `members/c7-e-w1/outputs/01_baseline.json` (6587 bytes, mtime 2026-12-22T10:15:25Z)
- `members/c7-e-w1/outputs/01_baseline.log` (6607 bytes, mtime 2026-12-22T10:15:25Z)
- `members/c7-e-w1/outputs/02_colrepl.json` (25805 bytes, mtime 2026-12-22T10:15:52Z)
- `members/c7-e-w1/outputs/02_colrepl.log` (6466 bytes, mtime 2026-12-22T10:15:52Z)
- `members/c7-e-w1/outputs/02b_pairrepl_pe0.json` (14687 bytes, mtime 2026-12-22T10:20:03Z)
- `members/c7-e-w1/outputs/02b_pairrepl_pe1.json` (14686 bytes, mtime 2026-12-22T10:20:03Z)
- `members/c7-e-w1/outputs/02b_pairrepl_pe2.json` (14688 bytes, mtime 2026-12-22T10:20:02Z)
- `members/c7-e-w1/outputs/02b_pairrepl_pe3.json` (14692 bytes, mtime 2026-12-22T10:20:01Z)
- `members/c7-e-w1/outputs/03_beA.json` (154616 bytes, mtime 2026-12-22T10:19:49Z)
- `members/c7-e-w1/outputs/03_csA.json` (145720 bytes, mtime 2026-12-22T10:19:49Z)
- `members/c7-e-w1/outputs/03_gsA.json` (152042 bytes, mtime 2026-12-22T10:19:49Z)
- `members/c7-e-w1/outputs/03_wiA.json` (155546 bytes, mtime 2026-12-22T10:19:49Z)
- `members/c7-e-w1/outputs/04_finalize.log` (727 bytes, mtime 2026-12-22T10:21:11Z)
- `members/c7-e-w1/outputs/04_summary.json` (38610 bytes, mtime 2026-12-22T10:21:11Z)
- `members/c7-e-w1/outputs/logs/02b_pe0.log` (228 bytes, mtime 2026-12-22T10:20:03Z)
- `members/c7-e-w1/outputs/logs/02b_pe1.log` (228 bytes, mtime 2026-12-22T10:20:03Z)
- `members/c7-e-w1/outputs/logs/02b_pe2.log` (227 bytes, mtime 2026-12-22T10:20:02Z)
- `members/c7-e-w1/outputs/logs/02b_pe3.log` (227 bytes, mtime 2026-12-22T10:20:01Z)
- `members/c7-e-w1/outputs/logs/03_beA.log` (8475 bytes, mtime 2026-12-22T10:19:48Z)
- `members/c7-e-w1/outputs/logs/03_csA.log` (5300 bytes, mtime 2026-12-22T10:19:48Z)
- `members/c7-e-w1/outputs/logs/03_gsA.log` (7353 bytes, mtime 2026-12-22T10:19:47Z)
- `members/c7-e-w1/outputs/logs/03_wiA.log` (8242 bytes, mtime 2026-12-22T10:19:48Z)
- `members/c7-e-w1/scripts/01_verify_baseline.py` (8399 bytes, mtime 2026-12-22T10:15:24Z)
- `members/c7-e-w1/scripts/02_colrepl.py` (8197 bytes, mtime 2026-12-22T10:15:46Z)
- `members/c7-e-w1/scripts/02b_pairrepl.py` (10850 bytes, mtime 2026-12-22T10:19:04Z)
- `members/c7-e-w1/scripts/03_search86.py` (21843 bytes, mtime 2026-12-22T10:17:58Z)
- `members/c7-e-w1/scripts/04_finalize.py` (21150 bytes, mtime 2026-12-22T10:21:05Z)
- `members/c7-e-w1/scripts/fast12.py` (10519 bytes, mtime 2026-12-22T10:14:21Z)
- `members/c7-e-w1/scripts/n12_lib86.py` (12890 bytes, mtime 2026-12-22T10:15:24Z)
- `members/c7-e-w1/scripts/own12_eval.py` (3044 bytes, mtime 2026-12-22T10:14:49Z)
- `members/c7-e-w1/scripts/run_search_phase86.sh` (933 bytes, mtime 2026-12-22T10:19:16Z)
- `members/c7-e-w1/submission.json` (38073 bytes, mtime 2026-12-22T10:21:11Z)
- `members/c7-e-w2/outputs/01_baseline.json` (3369 bytes, mtime 2026-12-22T10:20:37Z)
- `members/c7-e-w2/outputs/01_verify.log` (1855 bytes, mtime 2026-12-22T10:20:37Z)
- `members/c7-e-w2/outputs/02_colrepl_sweep.json` (25372 bytes, mtime 2026-12-22T10:20:02Z)
- `members/c7-e-w2/outputs/02_sweep.log` (4540 bytes, mtime 2026-12-22T10:20:02Z)
- `members/c7-e-w2/outputs/03_evo_860104.log` (216 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/03_ils_860103.log` (219 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/03_order_860105.log` (221 bytes, mtime 2026-12-22T10:21:14Z)
- `members/c7-e-w2/outputs/03_sa_single_860101.log` (218 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/03_sa_wide_860102.log` (218 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/03_search_evo_860104.json` (21836 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/03_search_ils_860103.json` (21867 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/03_search_order_860105.json` (21833 bytes, mtime 2026-12-22T10:21:14Z)
- `members/c7-e-w2/outputs/03_search_sa_single_860101.json` (22218 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/03_search_sa_wide_860102.json` (21832 bytes, mtime 2026-12-22T10:21:22Z)
- `members/c7-e-w2/outputs/04_summary.json` (9824 bytes, mtime 2026-12-22T10:21:27Z)
- `members/c7-e-w2/scripts/01_verify_baseline.py` (5552 bytes, mtime 2026-12-22T10:20:28Z)
- `members/c7-e-w2/scripts/02_sweep.py` (6355 bytes, mtime 2026-12-22T10:19:55Z)
- `members/c7-e-w2/scripts/03_search.py` (13425 bytes, mtime 2026-12-22T10:20:25Z)
- `members/c7-e-w2/scripts/04_finalize.py` (11597 bytes, mtime 2026-12-22T10:21:29Z)
- `members/c7-e-w2/scripts/n12_lib.py` (19176 bytes, mtime 2026-12-22T10:18:15Z)
- `members/c7-e-w3/README.md` (20769 bytes, mtime 2026-12-22T10:19:57Z)
- `members/c7-e-w3/outputs/00_explore.log` (5743 bytes, mtime 2026-12-22T10:13:23Z)
- `members/c7-e-w3/outputs/00_summary.json` (31205 bytes, mtime 2026-12-22T10:20:14Z)
- `members/c7-e-w3/outputs/00b_explore_feas.log` (6845 bytes, mtime 2026-12-22T10:13:49Z)
- `members/c7-e-w3/outputs/01_verify_baseline.json` (27307 bytes, mtime 2026-12-22T10:19:58Z)
- `members/c7-e-w3/outputs/01_verify_baseline.log` (224 bytes, mtime 2026-12-22T10:19:58Z)
- `members/c7-e-w3/outputs/02_guidance.json` (121631 bytes, mtime 2026-12-22T10:19:59Z)
- `members/c7-e-w3/outputs/02_guidance.log` (873 bytes, mtime 2026-12-22T10:19:59Z)
- `members/c7-e-w3/outputs/02b_feasible_classification.json` (137329 bytes, mtime 2026-12-22T10:19:59Z)
- `members/c7-e-w3/outputs/02b_feasible_classification.log` (44 bytes, mtime 2026-12-22T10:19:59Z)
- `members/c7-e-w3/outputs/03_probes.json` (442538 bytes, mtime 2026-12-22T10:20:00Z)
- `members/c7-e-w3/outputs/03_probes.log` (373 bytes, mtime 2026-12-22T10:20:00Z)
- `members/c7-e-w3/outputs/04_order_exact.json` (5053 bytes, mtime 2026-12-22T10:20:02Z)
- `members/c7-e-w3/outputs/04_order_exact.log` (367 bytes, mtime 2026-12-22T10:20:02Z)
- `members/c7-e-w3/outputs/05_propagation.json` (20079 bytes, mtime 2026-12-22T10:20:14Z)
- `members/c7-e-w3/outputs/05_propagation.log` (228 bytes, mtime 2026-12-22T10:20:14Z)
- `members/c7-e-w3/outputs/06_build_submission.log` (82 bytes, mtime 2026-12-22T10:20:14Z)
- `members/c7-e-w3/outputs/critical_words.json` (3185 bytes, mtime 2026-12-22T10:19:58Z)
- `members/c7-e-w3/scripts/00_explore_n12.py` (3097 bytes, mtime 2026-12-22T10:13:21Z)
- `members/c7-e-w3/scripts/00b_explore_feas.py` (3566 bytes, mtime 2026-12-22T10:13:47Z)
- `members/c7-e-w3/scripts/01_verify_baseline_86.py` (22297 bytes, mtime 2026-12-22T10:15:12Z)
- `members/c7-e-w3/scripts/02_feasibility_guidance_86.py` (25655 bytes, mtime 2026-12-22T10:15:56Z)
- `members/c7-e-w3/scripts/02b_feasible_classification_86.py` (7719 bytes, mtime 2026-12-22T10:17:20Z)
- `members/c7-e-w3/scripts/03_probes_86.py` (24086 bytes, mtime 2026-12-22T10:16:40Z)
- `members/c7-e-w3/scripts/04_order_exact_86.py` (12290 bytes, mtime 2026-12-22T10:17:50Z)
- `members/c7-e-w3/scripts/05_propagation_86.py` (19206 bytes, mtime 2026-12-22T10:18:31Z)
- `members/c7-e-w3/scripts/06_build_submission_86.py` (16536 bytes, mtime 2026-12-22T10:19:14Z)
- `members/c7-e-w3/scripts/baseline_data_12.py` (8089 bytes, mtime 2026-12-22T10:14:23Z)
- `members/c7-e-w3/scripts/hit_lib.py` (5242 bytes, mtime 2026-12-22T10:13:14Z)
- `members/c7-e-w3/scripts/mitm_lib.py` (2313 bytes, mtime 2026-12-22T10:13:14Z)
- `members/c7-e-w3/scripts/neighbor_lib.py` (3862 bytes, mtime 2026-12-22T10:13:14Z)
- `members/c7-e-w3/scripts/own_lib.py` (23167 bytes, mtime 2026-12-22T10:13:14Z)
- `members/c7-e-w3/scripts/run_all.sh` (784 bytes, mtime 2026-12-22T10:19:57Z)
- `members/c7-e-w3/submission.json` (31205 bytes, mtime 2026-12-22T10:20:14Z)
- `members/c7-pod-e/README.md` (4719 bytes, mtime 2026-12-22T10:20:46Z)
- `members/c7-pod-e/outputs/lead_phase86_summary.json` (8661 bytes, mtime 2026-12-22T10:20:51Z)
- `members/c7-pod-e/submission.json` (10839 bytes, mtime 2026-12-22T10:20:51Z)

## 3. Propagation audit — `outputs/ptc_phase86_propagation_audit*.json`

Not triggered: no strictly lower n12 candidate was found in the audited snapshot, so the n33 record-improvement claim does not arise. The propagation machinery was nevertheless validated on the baseline (dry run; see `outputs/ptc_phase86_propagation_audit_baseline.json`):

- n33 baseline `Rφ21 + Rφ12` = `1.505986090457734414147152494045588291185117068930102772737903635198563773703331320886882746397196500746718228283388208285119051259625994833982785932577945948187` (matches the prior record prefix through 80 decimals).
- n33 baseline R2 = `0.937645374175656587434050095684776095777675449762603550875377819186782668582230717893438495713552754409796845485590556174107609826783992248037436492231809268738`; Rφ remains positive, R2 positive.
- baseline dry-run checks: 35 total, 0 failed; full Cartesian D 1181313 validated in box/kernel, float product trie agrees with additive metrics.

### Structured claim scan over peer JSON/log/text files

- True improvement boolean flags (`strict_new_best_found`, `new_best_found`, `strict_decimal_improvement`, etc.): **0**.
- Explicitly-labelled Rφ fields (keys `R_phi`/`Rphi`/...) with value strictly below baseline by >1e−9: **0**.
- Log/text lines where an `R_phi`/`Rphi` label is followed by a value in (0.5, baseline−1e−9): **0**.

## 4. Peer snapshot status at report time

```json
{
 "c7-e-w1": {
  "exists": true,
  "n_files": 33,
  "submission": {
   "status": "BASELINE_HOLDS",
   "verdict": null,
   "summary": "None"
  },
  "final_files": [
   "README.md",
   "outputs/01_baseline.json",
   "outputs/01_baseline.log",
   "outputs/02_colrepl.json",
   "outputs/02_colrepl.log",
   "outputs/02b_pairrepl_pe0.json",
   "outputs/02b_pairrepl_pe1.json",
   "outputs/02b_pairrepl_pe2.json",
   "outputs/02b_pairrepl_pe3.json",
   "outputs/03_beA.json",
   "outputs/03_csA.json",
   "outputs/03_gsA.json",
   "outputs/03_wiA.json",
   "outputs/04_finalize.log",
   "outputs/04_summary.json",
   "scripts/01_verify_baseline.py",
   "scripts/02_colrepl.py",
   "scripts/02b_pairrepl.py",
   "scripts/03_search86.py",
   "scripts/04_finalize.py",
   "scripts/fast12.py",
   "scripts/n12_lib86.py",
   "scripts/own12_eval.py",
   "scripts/run_search_phase86.sh",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T10:21:11Z",
  "output_files": [
   "outputs/01_baseline.json",
   "outputs/01_baseline.log",
   "outputs/02_colrepl.json",
   "outputs/02_colrepl.log",
   "outputs/02b_pairrepl_pe0.json",
   "outputs/02b_pairrepl_pe1.json",
   "outputs/02b_pairrepl_pe2.json",
   "outputs/02b_pairrepl_pe3.json",
   "outputs/03_beA.json",
   "outputs/03_csA.json",
   "outputs/03_gsA.json",
   "outputs/03_wiA.json",
   "outputs/04_finalize.log",
   "outputs/04_summary.json"
  ]
 },
 "c7-e-w2": {
  "exists": true,
  "n_files": 23,
  "submission": {
   "status": "FINAL_COMPLETE",
   "verdict": "NO strictly lower n12 value found; baseline .559088280289615... holds; no R_phi<=0; no propagation",
   "summary": "None"
  },
  "final_files": [
   "README.md",
   "outputs/01_baseline.json",
   "outputs/01_verify.log",
   "outputs/02_colrepl_sweep.json",
   "outputs/02_sweep.log",
   "outputs/02b_ties_decimal.json",
   "outputs/03_evo_860104.log",
   "outputs/03_ils_860103.log",
   "outputs/03_order_860105.log",
   "outputs/03_sa_single_860101.log",
   "outputs/03_sa_wide_860102.log",
   "outputs/03_search_evo_860104.json",
   "outputs/03_search_ils_860103.json",
   "outputs/03_search_order_860105.json",
   "outputs/03_search_sa_single_860101.json",
   "outputs/03_search_sa_wide_860102.json",
   "outputs/04_summary.json",
   "scripts/01_verify_baseline.py",
   "scripts/02_sweep.py",
   "scripts/03_search.py",
   "scripts/04_finalize.py",
   "scripts/n12_lib.py",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T10:21:39Z",
  "output_files": [
   "outputs/01_baseline.json",
   "outputs/01_verify.log",
   "outputs/02_colrepl_sweep.json",
   "outputs/02_sweep.log",
   "outputs/02b_ties_decimal.json",
   "outputs/03_evo_860104.log",
   "outputs/03_ils_860103.log",
   "outputs/03_order_860105.log",
   "outputs/03_sa_single_860101.log",
   "outputs/03_sa_wide_860102.log",
   "outputs/03_search_evo_860104.json",
   "outputs/03_search_ils_860103.json",
   "outputs/03_search_order_860105.json",
   "outputs/03_search_sa_single_860101.json",
   "outputs/03_search_sa_wide_860102.json",
   "outputs/04_summary.json"
  ]
 },
 "c7-e-w3": {
  "exists": true,
  "n_files": 34,
  "submission": {
   "status": null,
   "verdict": null,
   "summary": "None"
  },
  "final_files": [
   "README.md",
   "outputs/00_explore.log",
   "outputs/00_summary.json",
   "outputs/00b_explore_feas.log",
   "outputs/01_verify_baseline.json",
   "outputs/01_verify_baseline.log",
   "outputs/02_guidance.json",
   "outputs/02_guidance.log",
   "outputs/02b_feasible_classification.json",
   "outputs/02b_feasible_classification.log",
   "outputs/03_probes.json",
   "outputs/03_probes.log",
   "outputs/04_order_exact.json",
   "outputs/04_order_exact.log",
   "outputs/05_propagation.json",
   "outputs/05_propagation.log",
   "outputs/06_build_submission.log",
   "outputs/critical_words.json",
   "scripts/00_explore_n12.py",
   "scripts/00b_explore_feas.py",
   "scripts/01_verify_baseline_86.py",
   "scripts/02_feasibility_guidance_86.py",
   "scripts/02b_feasible_classification_86.py",
   "scripts/03_probes_86.py",
   "scripts/04_order_exact_86.py",
   "scripts/05_propagation_86.py",
   "scripts/06_build_submission_86.py",
   "scripts/baseline_data_12.py",
   "scripts/hit_lib.py",
   "scripts/mitm_lib.py",
   "scripts/neighbor_lib.py",
   "scripts/own_lib.py",
   "scripts/run_all.sh",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T10:20:14Z",
  "output_files": [
   "outputs/00_explore.log",
   "outputs/00_summary.json",
   "outputs/00b_explore_feas.log",
   "outputs/01_verify_baseline.json",
   "outputs/01_verify_baseline.log",
   "outputs/02_guidance.json",
   "outputs/02_guidance.log",
   "outputs/02b_feasible_classification.json",
   "outputs/02b_feasible_classification.log",
   "outputs/03_probes.json",
   "outputs/03_probes.log",
   "outputs/04_order_exact.json",
   "outputs/04_order_exact.log",
   "outputs/05_propagation.json",
   "outputs/05_propagation.log",
   "outputs/06_build_submission.log",
   "outputs/critical_words.json"
  ]
 },
 "c7-pod-e": {
  "exists": true,
  "n_files": 3,
  "submission": {
   "status": "NO genuine improvement below n12 D153 Rphi.5590882802896151/no\u22640; w5 FINAL PASS docs,w3 FINAL COMPLETE ALL290/290 PASS docs,w2 FINAL COMPLETE docs;w1 outputs baseline/colrepl/states present final docs pending only;n33 unchanged.",
   "verdict": null,
   "summary": "None"
  },
  "final_files": [
   "README.md",
   "outputs/lead_phase86_summary.json",
   "submission.json"
  ],
  "last_mtime_utc": "2026-12-22T10:21:56Z",
  "output_files": [
   "outputs/lead_phase86_summary.json"
  ]
 }
}
```

## 5. Artifacts

- `scripts/audit_lib.py` — own F7/hitting/D/MITM/trie/Decimal library (vectorized float φ cross-checked against scalar).
- `scripts/01_audit_baseline.py` → `outputs/ptc_phase86_baseline_audit.json`, `outputs/01_baseline_audit.log`.
- `scripts/02_scan_and_audit.py` → `outputs/ptc_phase86_candidates_audit.json`, `outputs/ptc_phase86_candidate_inventory.json`, `outputs/ptc_phase86_poll_<tag>.json`, `outputs/02_scan*.log`.
- `scripts/03_audit_propagation.py` → `outputs/ptc_phase86_propagation_audit_baseline.json` (and `_<sha16>.json` for a lower candidate), logs `outputs/03_propagation*.log`.
- `scripts/04_final_report.py` → `README.md`, `submission.json`, `outputs/ptc_phase86_report.json`, `outputs/ptc_phase86_report.txt`.
- `scripts/05_near_tie_diagnostic.py` → `outputs/ptc_phase86_near_tie_diagnostic.json`, `outputs/05_near_tie_diagnostic.log` (precision-convergence check for w1's last-digit flag).

## 6. Verdict and limitations

**PASS.** Baseline n12 D153 exact: rank4 pivots[0,1,2,3], exhaustive hitting 0/2400 by two independent enumerations, D=153 by three MITM splits + direct 3^12 scan, Decimal100/120/180 Rphi/R2/RJ/Rfull reproduced; n33=n21 D7721 (+) n12 baseline propagation dry-run exact. No new best: all audited near-band candidates exact ties or worse, no invalid candidate.

Finite audits only. The search by w1/w2/w3 is stochastic/partial; absence of a lower candidate in the audited outputs is not a proof that none exists, and nothing here proves Rφ>0 asymptotically or changes the corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. EOH out of scope.
