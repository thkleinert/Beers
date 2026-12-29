NAME synth_ignored_coefficient
ROWS
 N obj
 L r1
 L r2
COLUMNS
    x obj 1
    x r1 1
    y obj 1e-8
    y r1 5e-10
    y r2 1e-6
RHS
    rhs r1 6
    rhs r2 1e4
BOUNDS
 UP bnd x 1
 UP bnd y 1e10
ENDATA
