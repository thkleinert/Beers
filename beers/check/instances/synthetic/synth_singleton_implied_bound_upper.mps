NAME synth_singleton_implied_bound_upper
ROWS
 N obj
 E r1
 E r2
 G r3
 L bm1
 L ff
COLUMNS
    v1 r1 -10
    v1 bm1 -10000
    v2 obj 1
    v2 r2 -6000
    v3 obj 1
    v3 r2 2000
    v3 r3 0.02
    v4 obj -1
    v4 r2 6000
    u0 obj 1
    u0 r1 -10
    u0 r2 -6000
    u0 bm1 -2
    v5 obj 1
    v5 r3 0.02
    w ff 1
RHS
    rhs r1 -10
    rhs r2 -16000
    rhs r3 0.07
    rhs bm1 -9997
    rhs ff 1
BOUNDS
 UP bnd v1 1
 UP bnd v2 3
 UP bnd v3 1
 UP bnd v4 1
 UP bnd u0 5
 UP bnd v5 5
 UP bnd w 1
ENDATA
