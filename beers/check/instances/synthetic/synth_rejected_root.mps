NAME          m
ROWS
 N  obj
 L  l1
 L  r1
 L  l2
 L  r2
 L  f1
COLUMNS
    M0  'MARKER'  'INTORG'
    x1  obj  -4.0
    x1  r1  1.0
    x1  r2  2.0
    M1  'MARKER'  'INTEND'
    M2  'MARKER'  'INTORG'
    x2  obj  -1.0
    x2  r2  2.0
    M3  'MARKER'  'INTEND'
    u0  l1  -1.0
    u0  r1  5000000.0
    u1  obj  1.0
    u1  l1  1.0
    u1  r1  -5000000.0
    u1  l2  1.0
    u1  r2  -5000000.0
    u2  obj  1.0
    u2  l2  -1.0
    u2  r2  5000000.0
    t  obj  3.5
    t  r1  -1.0
    w  f1  1.0
RHS
    RHS  r2  2.0
    RHS  f1  1.0
BOUNDS
 LO BND  x1  0.0
 UP BND  x1  1.0
 LO BND  x2  0.0
 UP BND  x2  1.0
 LO BND  u0  0.0
 UP BND  u0  1.0
 LO BND  u1  0.0
 UP BND  u1  1.0
 LO BND  u2  0.0
 UP BND  u2  1.0
 LO BND  t  0.0
 UP BND  t  3.0
 LO BND  w  0.0
 UP BND  w  1.0
ENDATA
