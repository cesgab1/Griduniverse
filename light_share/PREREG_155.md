# PREREG 155: does light feel the FULL extra pull?
Committed before data analysis (data files already on disk from iteration 143/144, not yet analysed this way).
A) Share of extra pull felt by light, eta:
   lensing-inferred g_lens = g_bar + eta (g_RAR(g_bar) - g_bar), with g_RAR the SPARC rotation-curve relation
   (iteration-135 fit, a = 1.13e-10, extrapolated). eta = 1: light feels the extra pull fully (space AND time
   curved, like ordinary gravity); eta = 0.5: only half (one of space/time); eta = 0: light ignores it.
   Data: Brouwer+2021 KiDS-1000 isolated lens RAR (full covariance), g_obs = 4 G ESD (B21's conversion, assumes the
   GR factor of 2 for light).
   Fit eta (one number) by generalised least squares over: (i) g_bar >= 1e-13 m/s^2 (closest to SPARC, least
   hot-gas sensitive) -- PRIMARY; (ii) all points; for both baryon models (standard, + hot gas).
   Systematic: stellar-mass calibration +/- 0.1 dex shifts g_bar; report eta at both ends.
   Free choices (count 4): primary range; baryon model; M* shift size; RAR function.
B) Environment in lensing: compare isolated vs all-galaxy lens RAR in the 4 stellar-mass bins (B21 Fig 9 vs A4).
   Neighbours' own mass ADDS lensing signal to the 'all' sample; a 'dimmed medium' near neighbours REMOVES some.
   Rule: if 'all' is LOWER than 'isolated' at matched g_bar by > 2 sigma -> dimming wins (supports 154);
   if higher -> confounded, inconclusive.
Expectation (written now): A) eta = 1 within ~0.2 (primary), 0.5 excluded; B) 'all' higher -> inconclusive.
