C1=0*15000e-6;
C2=1*110e-6;

Vmpp=41.21;
Impp=10.92;
Voc=48.03;%47.06467976;
Isc=11.66;
Pin=Vmpp*Impp;%450;
PV_Power_pu=3/3;

Ploss_pu=1*0.05;
fg=50;
Vbus=384;%400;
G_Vbus=3.64e-2;
n=30;%3*12;

Tr=1*.5;
Io=Vbus/Voc/n/PV_Power_pu;%0.8048;%.845;
P_IPV=.8;%0.6; %.015; %C=1000e-6
I_IPV=0*.5;
P_VBUS=1*10;
I_VBUS=1*150;
