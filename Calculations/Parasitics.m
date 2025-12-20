%Ferrite bead inductor (LFb)
L_fb=1.6e-6; % Inductance
fr_fb=100e6; % Resonance frequency
wr_fb=2*pi*fr_fb;
c_fb=1/(wr_fb^2*L_fb) % Parallel (inter winding) Capacitance
r_fb=450;   % Paralel (dumping) Resistance
rs_fb=20e-3; % Series (winding) Resistance

% Half of Inverter inductor (Lf1)
L_f1=594/2*1e-6; %270e-6; % Inductance
fr_Lf1=2.66e6; % Resonance frequency
wr_Lf1=2*pi*fr_Lf1;
c_Lf1=1/(wr_Lf1^2*L_f1) % Capacitance
r_Lf1=80e-3;    % Resistance

% Half of PCB layout inductor (Lt1)
l_lt1=50e-9; % Inductance

% Bypass output capacitor (Cfb)
C_fb=1e-9; % Capacitance
l_cfb=0.7e-9; % Inductance (ESL)
r_cfb=15e-3; % Resistance (ESR)

% Output capacitor (Cf)
%C_f=57e-9; %1e-6;% Capacitance
C_f=.68e-6;% Capacitance
l_cf=16e-9; % Inductance (ESL)
r_cf=95e-3; % Resistance (ESR)

% Grid inductor (Lg)
L_g=198e-6; % Inductance 
r_g=50e-3;    % Series (winding) Resistance



% Single-phase Inverter bridge output. Unipolar modulation
S=450; % Nominal aparent poer
Vbus=400; %DC bus voltage
Vac=230; % Line voltage
fsw=50e3; % Switching frequency
fac=50; % Line frequency
kr=500; % rise-time switching-period ratio
kf=500; % fall-time switching-period ratio
tr=1/fsw/kr % Rise time of output voltage
tf=1/fsw/kf % Fall time of output voltage

% Load impedance (Zac)
Zac=Vac^2/S; 





