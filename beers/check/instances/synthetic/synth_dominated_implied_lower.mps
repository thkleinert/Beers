NAME          SYNTHDOL
ROWS
 N  OBJROW
 L  R0
 L  R1
 L  R2
 L  RL
COLUMNS
    MARKER                 'MARKER'                 'INTORG'
    Z         OBJROW    -1
    Z         R1        1
    Z         R2        1
    MARKER                 'MARKER'                 'INTEND'
    V0        R0        -1
    V0        R1        30000000
    V0        R2        1
    V1        OBJROW    1
    V1        R0        1
    V1        R1        -30000000
    W         RL        1
RHS
    RHS       R1        1
    RHS       RL        1
BOUNDS
 UP BND       Z         1
 LO BND       V0        -1
 UP BND       V0        0
 LO BND       V1        -5
 UP BND       V1        0
 UP BND       W         1
ENDATA
