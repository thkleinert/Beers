NAME synth_weak_domination
ROWS
 N obj
 G r0
 L rl
COLUMNS
    MX 'MARKER' 'INTORG'
    X obj 1
    X r0 9000000000
    MV 'MARKER' 'INTEND'
    V obj 0.0000000005
    V r0 1
    W rl 1
RHS
    rhs r0 9000000000
    rhs rl 1
BOUNDS
 UP bnd X 1
 UP bnd V 10000000000
 UP bnd W 1
ENDATA
