S=450;
Vg=230;
TDD=5;
r=0.75;

%Rb=1.613;
%wripple=2*pi*10e3;

 Rb=Vg^2/S;
 wripple=2*pi*100e3;


%x(1)=Lf
%x(2)=L
%x(3)=Cf


format long g
syms x [1 3]

Param = [Rb, wripple, TDD, r];
rf=root_Lf_L_Cf(x,Param)

sol=solve(rf)
[sol.x1, sol.x2, sol.x3]
soln = double(ans)

