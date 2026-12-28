NAME synth_joint_pair
ROWS
 N OBJ
 L U1
 L RA1
 L RB1
 L RC1
 L RA2
 L RB2
 L RC2
COLUMNS
    X1 OBJ -1
    X1 U1 1
    X1 RA1 -1
    X1 RC1 1
    X2 OBJ -1
    X2 U1 1
    X2 RA2 -1
    X2 RC2 1
    Z1 OBJ -1
    Z1 RA1 1
    Z1 RB1 1
    Z1 RC1 -1
    Z2 OBJ -1
    Z2 RA2 1
    Z2 RB2 1
    Z2 RC2 -1
    W1 OBJ 3
    W1 RB1 -100
    W1 RC1 100
    W2 OBJ 3
    W2 RB2 -100
    W2 RC2 100
RHS
    RHS U1 120
    RHS RC1 100
    RHS RC2 100
BOUNDS
 UP BND W1 1
 UP BND W2 1
ENDATA
