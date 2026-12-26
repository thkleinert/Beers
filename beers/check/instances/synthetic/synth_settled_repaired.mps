NAME synth_settled_repaired
ROWS
 N obj
 E e0
 E e1
 E e2
 L m1
COLUMNS
    M0 'MARKER' 'INTORG'
    x0 e0 -1
    x0 m1 10
    x1 e1 -3
    M1 'MARKER' 'INTEND'
    y0 e0 200
    y0 m1 0.01
    y1 e2 200
    y1 m1 0.03
    y2 e0 0.01
    y2 e1 -0.01
    y2 m1 0.000002
    y3 e1 3
    y3 e2 3
    y4 obj -1
    y4 e1 -2
    y4 e2 1
RHS
    rhs e0 4
    rhs e1 11
    rhs e2 39
    rhs m1 10.0009
BOUNDS
 UP bnd x0 1
 UP bnd x1 1
 UP bnd y0 0.02
 UP bnd y2 300
 UP bnd y3 10
ENDATA
