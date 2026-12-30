NAME synth_settled_offset
ROWS
 N obj
 E e0
 E e1
 L i0
 L i1
 L m0
 L bud
COLUMNS
    M0 'MARKER' 'INTORG'
    x0 bud 1
    x1 obj -3
    x1 e0 -0.002
    x1 m0 100
    x1 bud 1
    x2 obj -2
    x2 bud 1
    x3 obj 1
    x3 bud 1
    x4 obj 4
    x4 e1 0.0003
    x4 i0 2
    x4 bud 1
    M1 'MARKER' 'INTEND'
    y0 obj 2000
    y0 e0 -2
    y0 i1 -3000
    y0 m0 3
    y1 obj 0.002
    y1 e0 -0.000001
    y1 e1 0.0000002
    y1 i1 -0.003
    y2 obj 15
    y2 e0 0.002
    y2 e1 0.0001
    y3 obj 300
    y3 i0 200
    y3 m0 0.3
    y4 obj 0.1
    y4 e1 -0.00001
    y4 i0 -0.3
    y4 i1 -0.1
    y4 m0 0.0003
RHS
    rhs obj -1000000
    rhs e0 -0.004
    rhs e1 0.0003
    rhs i0 5
    rhs i1 -10
    rhs m0 200.025
    rhs bud 4
BOUNDS
 UP bnd x0 1
 UP bnd x1 2
 UP bnd x2 1
 UP bnd x3 3
 UP bnd x4 1
 LO bnd y0 0.001
 UP bnd y0 0.003
 LO bnd y1 1000
 UP bnd y1 5000
 UP bnd y2 7
 UP bnd y3 0.04
 UP bnd y4 60
ENDATA
