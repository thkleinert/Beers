NAME synth_stuffing_excess
ROWS
 N obj
 L bm
 L sm
 L ff
COLUMNS
    v0 obj -4000
    v0 bm -5000
    v0 sm 0.004
    v5 obj 1
    v5 sm -0.004
    v6 obj -5000
    v6 sm 0.004
    w ff 1
RHS
    rhs bm -4999
    rhs sm 0.004
    rhs ff 1
BOUNDS
 UP bnd v0 1
 UP bnd v5 1
 UP bnd v6 2
 UP bnd w 1
ENDATA
