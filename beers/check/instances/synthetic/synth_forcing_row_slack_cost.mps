NAME synth_forcing_row_slack_cost
ROWS
 N obj
 L f4
 G l1
 L bm
COLUMNS
    x0 obj -10000
    x0 l1 -0.002
    x0 bm -10000
    x1 l1 -0.003
    y1 f4 0.5
    y1 l1 0.003
    y3 obj 9999
    y3 bm 1
RHS
    rhs l1 -0.002
    rhs bm -9998
BOUNDS
 UP bnd x0 1
 UP bnd x1 1
 UP bnd y1 1
 UP bnd y3 1
ENDATA
