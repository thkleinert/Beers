NAME synth_settled_infeasible
ROWS
 N obj
 E e0
 L i0
 G i1
 G i2
 L m0
 L m1
 L c0
 L bud
COLUMNS
    M0 'MARKER' 'INTORG'
    x0 obj -2
    x0 i0 2
    x0 m1 100000
    x0 bud 1
    x1 obj 1
    x1 i0 4
    x1 i1 2
    x1 bud 1
    x2 obj 2
    x2 e0 -3
    x2 bud 1
    x3 obj 4
    x3 m0 100000
    x3 bud 1
    M1 'MARKER' 'INTEND'
    y0 obj 0.2
    y0 e0 -0.1
    y0 i2 0.01
    y0 c0 0.1
    y1 i1 -30
    y2 obj 3000
    y2 e0 3000
    y3 obj 2
    y3 e0 2
    y3 i2 0.3
    y3 m1 1
    y4 obj -3
    y5 obj -30
    y5 i1 -30
    y6 obj 3
    y6 e0 1
    y6 i0 -1
    y6 m0 2
    y6 c0 1
    y7 obj 6
    y7 i0 1
    y7 i2 0.2
    y7 m1 3
RHS
    rhs e0 5
    rhs i0 6
    rhs i1 -19
    rhs i2 1.5
    rhs m0 100008
    rhs m1 100006
    rhs c0 9
    rhs bud 3
BOUNDS
 UP bnd x0 1
 UP bnd x1 1
 UP bnd x2 3
 UP bnd x3 1
 UP bnd y1 1
 UP bnd y2 0.003
 UP bnd y3 4
 UP bnd y4 7
 UP bnd y5 0.7
 UP bnd y6 4
 UP bnd y7 4
ENDATA
