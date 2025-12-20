S=450;
Vg=230;
TDD=5;
r=0.75;
fsw=50e3;
Vdc=400;
k_rp=0.1; %Ripple percentace of In

Ts=1/fsw;
Rb=Vg^2/S;
wripple=2*pi*2*fsw;
In=Vg/Rb;
dipp=sqrt(2)*In*k_rp

Lf=590e-6 %Vdc*Ts/(8*dipp)
Lg=Lf*(1-r)/r
Lg_=Lg; %200e-6;
Cf_=0.057e-6;


options = optimoptions('fsolve','Display','none','PlotFcn',@optimplotfirstorderopt);
options.Display = 'iter';
options.StepTolerance = 1e-20;
options.Algorithm='levenberg-marquardt';
options.MaxFunctionEvaluations = 6e2;
options.MaxIterations = 4.000000e+02;
%options.TolFun=1e-18;

Param = [Rb, wripple, TDD, r, Lf];
fun = @(x)root_Lg_Cf(x,Param);


x0 = [Lg_,Cf_];
x = fsolve(fun,x0,options);

Lg=x(1)
Cf=x(2)