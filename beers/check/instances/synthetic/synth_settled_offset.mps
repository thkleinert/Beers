NAME synth_settled_offset
ROWS
 N obj
 E e0
 E e1
 E e2
 L i0
 L i1
 L m0
 L m1
 L m2
 L bud
COLUMNS
    M0 'MARKER' 'INTORG'
    x0 obj -1
    x0 e0 -1
    x0 e1 -2
    x0 e2 3
    x0 i1 -2
    x0 m1 10
    x0 bud 1
    x1 obj -4
    x1 e1 -3
    x1 i1 -1
    x1 m0 1000
    x1 m2 10000000
    x1 bud 1
    M1 'MARKER' 'INTEND'
    y0 obj 200
    y0 e0 200
    y0 i1 200
    y0 m0 200
    y0 m1 0.01
    y1 e2 200
    y1 i1 100
    y1 m0 200
    y1 m1 0.03
    y1 m2 10000
    y2 obj 0.02
    y2 e0 0.01
    y2 e1 -0.01
    y2 e2 0.02
    y2 i1 -0.01
    y2 m0 0.02
    y2 m1 0.000002
    y3 e1 3
    y3 e2 3
    y3 i0 300
    y3 m2 100
    y4 obj -4
    y4 e1 -2
    y4 e2 1
    y4 i1 1
    y4 m2 300
RHS
    rhs obj -1000000
    rhs e0 4
    rhs e1 15
    rhs e2 37
    rhs i0 3300
    rhs i1 10
    rhs m0 3008
    rhs m1 10.0009
    rhs m2 30002300
    rhs bud 4
BOUNDS
 UP bnd x0 1
 UP bnd x1 3
 UP bnd y0 0.02
 UP bnd y1 0.1
 UP bnd y2 300
 UP bnd y3 10
 LO bnd y4 -2
ENDATA
