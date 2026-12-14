// Axisymmetric thick-walled cylinder under internal pressure (meridian cross-section in r-z plane)
a = 1.0;
b = 1.5;
H = 0.25;
ref = 0.05;

Point(1) = {a, 0.0, 0.0, ref};
Point(2) = {b, 0.0, 0.0, ref};
Point(3) = {b, H,   0.0, ref};
Point(4) = {a, H,   0.0, ref};

Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 1};

Line Loop(1) = {1, 2, 3, 4};
Plane Surface(1) = {1};

Transfinite Curve {1, 3} = 13 Using Progression 1;
Transfinite Curve {2, 4} = 3 Using Progression 1;
Transfinite Surface {1};
Recombine Surface {1};

Physical Curve("bottom") = {1};
Physical Curve("outer")  = {2};
Physical Curve("top")    = {3};
Physical Curve("inner")  = {4};
Physical Surface("surf1") = {1};
