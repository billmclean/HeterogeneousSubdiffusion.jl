a = 2.0; // major axis of outer ellipse (-a, a) x {0}
b = 1.2; // minor axis of outer ellipse {0} x (-b, b)

Point(1) = {0, 0, 0};
Point(2) = {a, 0, 0};
Point(3) = {-a, 0, 0};
Point(4) = {0, b, 0};
Point(5) = {0, -b, 0};

Ellipse(1) = {2, 1, 2, 4};
Ellipse(2) = {4, 1, 3, 3};
Ellipse(3) = {3, 1, 3, 5};
Ellipse(4) = {5, 1, 2, 2};

Curve Loop(1) = {1, 2, 3, 4};

r = 0.3;   // radius of inner circle
cx = 1.00; // coordinates of
cy = 0.00; // centre of inner circle

Point(6) = {cx, cy, 0};
Point(7) = {cx + r, cy, 0};
Point(8) = {cx + r * Cos(2*Pi/3), cy + r * Sin(2*Pi/3), 0};
Point(9) = {cx + r * Cos(-2*Pi/3), cy + r * Sin(-2*Pi/3), 0};

Circle(5) = {7, 6, 8};
Circle(6) = {8, 6, 9};
Circle(7) = {9, 6, 7};

Curve Loop(2) = {5, 6, 7};

Surface(1) = {1,  -2};
Surface(2) = {2};

Physical Curve("Gamma") = {1, 2, 3, 4};
Physical Surface("Omega1") = {1};
Physical Surface("Omega2") = {2};
