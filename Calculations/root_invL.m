function F = root_invL(x_,Param)
%Param = [Rb, wripple, TDD,r]
x=1e-6.*x_;
F=1/x^3+Param(2)*Param(3)/(50*Param(1))*(1/x^2)-Param(4)*(1-Param(4))*Param(3)*Param(2)^3/(50*Param(1)^3);