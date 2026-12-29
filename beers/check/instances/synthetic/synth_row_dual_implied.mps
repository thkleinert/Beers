NAME synth_row_dual_implied
ROWS
 N obj
 L r1
 L r2
 G c
COLUMNS
    M0 'MARKER' 'INTORG'
    x r1 -10000000
    x r2 10000000
    M1 'MARKER' 'INTEND'
    y obj 1
    y r1 30000000
    y r2 30000000
    y c 1
RHS
    rhs r1 30000000
    rhs r2 50000000
    rhs c -5
BOUNDS
 UP bnd x 1
 MI bnd y
ENDATA
