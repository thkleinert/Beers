NAME synth_nearly_dominated
ROWS
 N obj
 E r0
 G r1
 L rl
COLUMNS
    MZ 'MARKER' 'INTORG'
    Z obj 1
    Z r0 1
    Z r1 2
    MA 'MARKER' 'INTEND'
    A r0 1
    A r1 1
    B r0 1
    B r1 1.0000000005
    W rl 1
RHS
    rhs r0 1000000
    rhs r1 1000000.0003
    rhs rl 1
BOUNDS
 UP bnd Z 1
 UP bnd A 1000000
 UP bnd B 1000000
 UP bnd W 1
ENDATA
