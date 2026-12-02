# RESULT 142: does the measured external effect grow faster than neighbours' static pull?
Prereg: PREREG_142.md. Code: parse_chae.py, iter142_busy.py. Data: Chae+2021 Tables 2-3 (PDF attached by Coalesce;
text extracted with pdftotext, sha256 e0506ca3...); 101 galaxies matched (Table 3 has 109 rows).
| bound | ratio measured/static, quiet / middle / busy | busy - quiet | Spearman(measured, static) |
|---|---|---|---|
| max clustering | 23.0 / 9.6 / 7.3 | -15.7 +/- 8.7 (-1.8 sigma) | +0.03 |
| no clustering | 221 / 69 / 55 | -165 +/- 74 (-2.2 sigma) | +0.03 |
The measured effect (median ~0.05-0.09) does not follow the static estimate galaxy by galaxy at all (rho = +0.03),
so the ratio FALLS mechanically as the denominator rises -- that fall is not evidence for anything. (Absolute ratios
>> 1 reflect different definitions/normalisations of the two quantities and are not interpreted.)
Verdict by the pre-registered rule: no foam-like excess in busy surroundings (the trend is, if anything, the other
way, and explained by noise). Expectation 'no significant rise': HIT; 'roughly flat': MISS (falls ~2 sigma, a
ratio artefact).
LESSON 142: galaxy by galaxy, the fitted external effect is too noisy to track environment at all; Chae et al.'s
environmental signal appears only when galaxies are grouped by region. A busyness-beyond-static-pull test needs
(a) region-level grouping and (b) a real MOTION measure for neighbours (a group catalogue with velocity
dispersions). With what we can access, the foam's distinctive prediction is untested, not supported.
