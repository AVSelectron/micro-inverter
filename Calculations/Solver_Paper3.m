S=450;
Vg=230;
TDD=5;
r=0.75;

%Rb=1.613;
%wripple=2*pi*10e3;

Rb=Vg^2/S;
wripple=2*pi*100e3;




%Lf_=81.5/2; %Initial value [uH]
%Lg_=27.2/2; %Initial value [uH]
%Cf_=41.8/2; %Initial value [uF]
Lf_=590; %Initial value [uH]
Lg_=250; %Initial value [uH]
Cf_=.68; %Initial value [uF]
L_=Lf_+Lg_; % Initial value [uH]

%x(1)=Lf
%x(2)=L
%x(3)=Cf
options = optimoptions('fsolve','Display','none','PlotFcn',@optimplotfirstorderopt);
options.Display = 'iter';
options.StepTolerance = 1e-20;
options.Algorithm='trust-region-dogleg';
options.MaxFunctionEvaluations = 6e2;
options.MaxIterations = 4.000000e+02;
options.TolFun=1e-14;

Param = [Rb, wripple, TDD, r];
fun = @(x)root_Lf_L_Cf(x,Param);


x0 = [Lf_,L_,Cf_];
x = fsolve(fun,x0,options);

Lf=x(1)
Lg=x(2)-x(1)
Cf=x(3)


% options = optimoptions('fsolve','Display','none','PlotFcn',@optimplotfirstorderopt);
% options.Display = 'iter';
% options.StepTolerance = 1e-20;
% options.Algorithm='trust-region-dogleg';
% options.MaxFunctionEvaluations = 6e2;
% options.MaxIterations = 4.000000e+02;
% options.TolFun=1e-14;
fun = @(y)root_invL(y,Param);

L2 = fsolve(fun,L_,options);
Lf2=L2*r
Lg2=L2-Lf2
Cf2=L2/Rb^2

Leq=Lf2*Lg2/(Lf2+Lg2)
Ceq=1*Cf2
fres=1/(2*pi*sqrt(Leq*Ceq*1e-12))

L=L2*1e-6;
C=Ceq*1e-6;
Rf=1/(3*2*pi*fres*C)

Y=(1/(Param(4)*(1-Param(4))*L^2*C))/(Param(2)*(Param(2)^2-1/(Param(4)*(1-Param(4))*L*C)))

% Evaluate Y across a grid of capacitance (C) and angular frequency (Param(2))
C_span = linspace(0.5*C, 1.5*C, 200); % sweep around the operating point
omega_span = linspace(0.5*Param(2), 1.5*Param(2), 200);
[C_grid, omega_grid] = meshgrid(C_span, omega_span);

% Compute Y while avoiding the singularity where the denominator vanishes
den_common = Param(4) * (1 - Param(4));
den_LC = den_common * L .* C_grid;
singularity_mask = abs(omega_grid.^2 - 1 ./ den_LC) < 1e-9;

Y_grid = (1 ./ (den_common * L^2 .* C_grid)) ./ ...
    (omega_grid .* (omega_grid.^2 - 1 ./ den_LC));
Y_grid(singularity_mask) = NaN;

figure;
surf(C_grid * 1e6, omega_grid / (2 * pi * 1e3), Y_grid);
xlabel('C [uF]');
ylabel('f [kHz]');
zlabel('Y');
title('Y(C, \omega)');
shading interp;
view(135, 30);

% Plot Y(C) for the nominal Param(2)
omega_const = Param(2);
den_LC_line = den_common * L .* C_span;
singularity_mask_line = abs(omega_const.^2 - 1 ./ den_LC_line) < 1e-9;

Y_line = (1 ./ (den_common * L^2 .* C_span)) ./ ...
    (omega_const .* (omega_const.^2 - 1 ./ den_LC_line));
Y_line(singularity_mask_line) = NaN;

figure;
plot(C_span * 1e6, Y_line, 'LineWidth', 1.5);
xlabel('C [uF]');
ylabel('Y');
title(sprintf('Y(C) at \\omega = %.2f krad/s', omega_const / 1e3));
grid on;

% Solve for [Lf, L] with Cf fixed using root_Lf_L_Cf
Cf_fixed = Cf_; % choose the capacitance value to lock (in uF)
x0_fixed = [Lf_/10; L_/10]; % initial guess for [Lf, L]
fun_fixedCf = @(x12) root_Lf_L_fixedCf(x12, Param, Cf_fixed);
x_sol_fixed = fsolve(fun_fixedCf, x0_fixed, options);

Lf_fixed = x_sol_fixed(1)
L_fixed = x_sol_fixed(2)
Lg_fixed = x_sol_fixed(2)-Lf_fixed

Leq_fixed=Lf_fixed*Lg_fixed/(Lf_fixed+Lg_fixed)
fres_fixed=1/(2*pi*sqrt(Leq_fixed*Cf_fixed*1e-12))
Rf_fixed=1/(3*2*pi*fres_fixed*Cf_fixed*1e-6)

f_sw=50e3; %Switching frequency
fg=50; % Grid frequency
fres_set=f_sw/3
wres_set=2*pi*fres_set;
Cf_set=1/(Lg*Lf*1e-6/(Lg+Lf)*wres_set^2)
Cf_comm=680e-9
Qc=Vg^2*2*pi*fg*Cf_comm
kQ=Qc/S*100
wres_comm=1/sqrt(Lg*Lf*1e-6/(Lg+Lf)*Cf_comm)
Rf_fixed=1/(3*wres_comm*Cf_comm)






function F12 = root_Lf_L_fixedCf(x12, Param, Cf_fixed)
    % Helper to reuse root_Lf_L_Cf while keeping x3 constant
    F = root_Lf_L_Cf([x12(:); Cf_fixed], Param);
    F12 = F(1:2);
end


