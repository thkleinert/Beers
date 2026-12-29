NAME synth_equation_slack_neg
ROWS
 N obj
 L bm
 E sm
 L r1
 L ff
COLUMNS
    v0 bm -2000
    v0 sm -0.002
    v1 obj -1
    v1 bm 1
    v1 r1 -1
    v4 obj -10000
    v4 sm -0.005
    v6 sm -0.009
    w ff 1
RHS
    rhs bm -1998
    rhs sm -0.002
    rhs r1 -1
    rhs ff 1
BOUNDS
 UP bnd v0 1
 LO bnd v1 1
 UP bnd v1 20
 UP bnd v4 1
 UP bnd v6 1
 UP bnd w 1
ENDATA
