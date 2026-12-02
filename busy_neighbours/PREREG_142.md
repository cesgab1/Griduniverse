# PREREG 142: does a galaxy's measured external effect grow faster than its neighbours' static pull?
Committed before code. Foam/yield-stress idea: busy surroundings fluidise the medium beyond what their static pull
alone does. Full test needs neighbours' MOTION (not available here); this is the weaker, feasible version.
Data: Chae et al. 2021 (ApJ 921, 104; PDF attached by Coalesce): Table 2 = external-field strength e~ FITTED from
each SPARC galaxy's rotation curve (dynamics); Table 3 = Newtonian environmental field e_N,env estimated from the
surrounding visible matter (static pull), two bounds: 'max clustering' and 'no clustering'.
Test: ratio R = e~ / e_N,env per galaxy; compare its median across tertiles of e_N,env (busier = larger static
pull); also Spearman(e~, e_N,env).
 Static (MOND-like) expectation: R flat across tertiles (dynamics tracks static pull).
 Foam expectation: R RISES with e_N,env (busy regions show more effect than their static pull).
Claim 'foam-like excess' only if the top-vs-bottom tertile R difference > 2 sigma (bootstrap) in BOTH clustering
bounds. Fits with e~ <= 0 kept as values (ratio may be negative).
Expectation (written now): Chae et al. report agreement within uncertainties -> R roughly flat, no significant rise;
large per-galaxy scatter. Limitation: environment strength is a proxy for busyness, not motion itself.
