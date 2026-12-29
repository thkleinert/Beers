NAME synth_pair_row_residual
ROWS
 N obj
 L bm
 L sm
 L f0
COLUMNS
    v0 obj 10000
    v0 bm -10000
    v0 sm 0.004
    y3 sm 0.008
    y3 f0 -0.2
RHS
    rhs bm -9998
    rhs sm 0.004
BOUNDS
 UP bnd v0 1
 UP bnd y3 1
ENDATA
