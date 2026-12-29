NAME synth_redundant_equation
ROWS
 N obj
 L bm
 L sm
 L f0
COLUMNS
    v0 obj 10000
    v0 bm -10000
    v0 sm 0.004
    v1 obj 400
    v1 f0 0.02
    y0 sm 0.004
    y2 sm 0.006
    y2 f0 -0.02
RHS
    rhs bm -9999
    rhs sm 0.004
    rhs f0 0.03
BOUNDS
 UP bnd v0 1
 UP bnd v1 5
 UP bnd y0 1
 UP bnd y2 5
ENDATA
