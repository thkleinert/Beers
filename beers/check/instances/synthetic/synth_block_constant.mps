NAME synth_block_constant
ROWS
 N OBJ
 G U0
 G U1
 G F0
 L F1
 L F2
COLUMNS
 M1 'MARKER' 'INTORG'
 x0 OBJ 1
 x0 U0 1
 x0 U1 -1
 x0 F0 1
 x0 F1 -1
 x0 F2 2
 M2 'MARKER' 'INTEND'
 y0 OBJ 0
 y0 U0 -1
 y0 F0 1
 y0 F2 2
 y1 OBJ 1
 y1 F0 2
 y1 F2 -1
 y2 OBJ 2
 y2 U1 1
 y2 F0 -1
 y2 F1 1
RHS
 RHS U1 -1
 RHS F0 -1
 RHS F1 3
 RHS F2 2
BOUNDS
 LO B x0 0
 UP B x0 1
 FX B y0 0
 LO B y1 1
 UP B y1 4
 LO B y2 -1
 UP B y2 4
ENDATA
