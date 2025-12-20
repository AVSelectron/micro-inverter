function F = root_Lg_Cf(x,Param)

%Param = [Rb, wripple, TDD, r, Lf]
scale=1;%e-6;
Lg=x(1)*scale;
Cf=x(2)*scale;

%x=scale.*x_;

Lf=Param(5)*scale;
L=Lf+Lg;
Rb=Param(1);
wripple=Param(2);
TDD=Param(3);
r=Param(4);


F(1) = Lf/L-r;
F(2) = (1/(r*(1-r)*L^2*Cf))/(wripple*(wripple^2-1/(r*(1-r)*L*Cf)))-TDD/(50*Rb);


