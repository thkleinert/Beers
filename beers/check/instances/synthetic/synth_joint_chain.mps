NAME synth_joint_chain
ROWS
 N OBJ
 L R1
 L R2
 L R3
 L R4
 L R5
 L RX
 L RT
COLUMNS
    M1 'MARKER' 'INTORG'
    X OBJ -1
    X RX 1
    X RT -1
    M2 'MARKER' 'INTEND'
    Y1 OBJ 1
    Y1 R1 1
    Y1 RX 1
    Y2 R1 -1
    Y2 R2 1
    Y3 R2 -1
    Y3 R3 1
    Y4 R3 -1
    Y4 R4 1
    Y5 R4 -1
    Y5 R5 1
    Y6 OBJ 1
    Y6 R5 -1
    T OBJ 2
    T RT 1
RHS
    RHS RX 9
BOUNDS
 UP BND X 3
 UP BND Y1 5
 UP BND Y2 5
 UP BND Y3 5
 UP BND Y4 5
 UP BND Y5 5
 UP BND Y6 5
 UP BND T 9
ENDATA
