vpv=36; %PV panel voltage
n=7; %Transformer turns ratio
d2=.2825; %Duty cycle Q2
fsw=200e3;
Vout=400; %DC output voltage

C1=8.5e-6
C3=220e-9

C2=C1;
C3_=1/n^2*C1
C4=C3;
Ce=C1*n^2*C3/(C1+n^2*C3)

vc1=d2/(1-d2)*vpv
vc2=vpv
vdc1=1/(1-d2)*vpv
vdc2=n*vdc1
vc3=n*vc1
vc4=n*vc2

tau=1/(4*pi^2*fsw^2)

Ll_tau=tau/Ce

%P=1/(fsw*Ls)*vpv*(1-d1)^2*(vpv-d1*Vout/n)

LR_pu=.1;


%Ls=vpv^2*(1-n*vpv/Vout*(1-LR_pu))^2*LR_pu/(P*fsw)

Cs1=2.7e-9;
Ls=.67e-6;
Ii=3.64;
I1=10.76;
V2=76.8;
tf=8.17e-8;
wo=1/sqrt(2*Cs1*Ls)
e=I1/wo*sin(wo*tf)-Ii*tf-2*Cs1*V2
deltaI=I1*cos(wo*tf)-Ii



