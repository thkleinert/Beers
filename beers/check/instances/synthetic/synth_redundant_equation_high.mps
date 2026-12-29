NAME synth_redundant_equation_high
ROWS
 N obj
 E eq
 L f0
COLUMNS
    x obj 1
    x f0 -1
    y0 obj -10000
    y0 eq 0.004
    y1 eq 0.004
    y2 f0 1
RHS
    rhs obj -9990
    rhs eq 0.0039996
BOUNDS
 UP bnd x 1
 LO bnd y0 0.9999
 UP bnd y0 1
 UP bnd y1 0.0001
 UP bnd y2 1
ENDATA
