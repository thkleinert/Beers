NAME synth_settled_gap
ROWS
 N obj
 E e0
 E e1
 G i0
 G i1
 L m0
 L m1
 L m2
 L c0
 L bud
COLUMNS
    M0 'MARKER' 'INTORG'
    x0 obj -1
    x0 e0 -2
    x0 e1 -1000
    x0 m2 1000
    x0 bud 1
    x1 obj 1
    x1 e0 3
    x1 e1 -3000
    x1 m0 100000
    x1 m1 10000000
    x1 bud 1
    M1 'MARKER' 'INTEND'
    y0 obj 3
    y0 e0 2
    y0 m2 0.0003
    y1 obj -2000
    y2 obj -1
    y2 e1 3000
    y2 i0 0.03
    y2 m0 1
    y2 m1 20
    y3 obj 4
    y3 m0 1
    y3 m2 0.0003
    y4 obj 4000
    y4 e0 1000
    y4 e1 -2000000
    y4 c0 1000
    y5 obj 10
    y5 e1 -1000
    y5 m2 0.0001
    y6 obj 3
    y6 e0 -2
    y6 e1 2000
    y6 i1 -300
    y6 m0 1
    y7 obj -1
    y7 e0 -2
    y7 i0 0.03
    y7 i1 -100
RHS
    rhs e0 -2
    rhs e1 -13000
    rhs i0 0.08
    rhs i1 -800
    rhs m0 100003
    rhs m1 10000000
    rhs m2 3000.0027
    rhs c0 1
    rhs bud 3
BOUNDS
 UP bnd x0 3
 UP bnd x1 1
 UP bnd y0 7
 LO bnd y1 0.001
 UP bnd y1 0.011
 LO bnd y2 -2
 UP bnd y2 -1
 LO bnd y3 -2
 UP bnd y3 7
 UP bnd y4 0.003
 UP bnd y5 10
 UP bnd y6 5
 LO bnd y7 -2
ENDATA
