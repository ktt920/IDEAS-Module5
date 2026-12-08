clear;
clc;
close all;

%% 1. Import data

control = readmatrix('Control_Cyclic_2Hz.txt');
elastase = readmatrix('Elastase_Cyclic_2Hz.txt');
collagenase = readmatrix('Collagenase_Cyclic_2Hz.txt');

Treatment = ["Control"; "Elastase"; "Collagenase"];

%% 2. Extract and decimate data

% Control
t_C = control(1:10:end,1);
F_C = decimate(control(:,4),10);
u_C = decimate(control(:,8),10);

% Elastase
t_E = elastase(1:10:end,1);
F_E = decimate(elastase(:,4),10);
u_E = decimate(elastase(:,8),10);

% Collagenase
t_CO = collagenase(1:10:end,1);
F_CO = decimate(collagenase(:,4),10);
u_CO = decimate(collagenase(:,8),10);

%% 3. Select the same cycles as the hysteresis analysis

% Control - 20 cycles
idx_C = 2700:3699;
t_C = t_C(idx_C);
F_C = F_C(idx_C);
u_C = u_C(idx_C);

% Elastase - 20 cycles
idx_E = 2700:3699;
t_E = t_E(idx_E);
F_E = F_E(idx_E);
u_E = u_E(idx_E);

% Collagenase - 10 cycles
idx_CO = 2700:3199;
t_CO = t_CO(idx_CO);
F_CO = F_CO(idx_CO);
u_CO = u_CO(idx_CO);

%% 4. Baseline correction

t_C = t_C - t_C(1);
F_C = F_C - min(F_C);
u_C = u_C - min(u_C);

t_E = t_E - t_E(1);
F_E = F_E - min(F_E);
u_E = u_E - min(u_E);

t_CO = t_CO - t_CO(1);
F_CO = F_CO - min(F_CO);
u_CO = u_CO - min(u_CO);

%% 5. Calculate velocity

v_C = gradient(u_C,t_C);
v_E = gradient(u_E,t_E);
v_CO = gradient(u_CO,t_CO);

%% 6. Standard Voigt model
% F = k*x + c*v

A_C = [u_C v_C];
M_C = A_C\F_C;
F_pred_C = A_C*M_C;

A_E = [u_E v_E];
M_E = A_E\F_E;
F_pred_E = A_E*M_E;

A_CO = [u_CO v_CO];
M_CO = A_CO\F_CO;
F_pred_CO = A_CO*M_CO;

% Standard model parameters
k = [M_C(1); M_E(1); M_CO(1)];
c = [M_C(2); M_E(2); M_CO(2)];

%% 7. Quadratic Voigt model
% F = k1*x + k2*x^2 + c*v

Amod_C = [u_C u_C.^2 v_C];
Mmod_C = Amod_C\F_C;
Fmod_C = Amod_C*Mmod_C;

Amod_E = [u_E u_E.^2 v_E];
Mmod_E = Amod_E\F_E;
Fmod_E = Amod_E*Mmod_E;

Amod_CO = [u_CO u_CO.^2 v_CO];
Mmod_CO = Amod_CO\F_CO;
Fmod_CO = Amod_CO*Mmod_CO;

%% 8. Cubic Voigt model
% F = k1*x + k2*x^2 + k3*x^3 + c*v

Acub_C = [u_C u_C.^2 u_C.^3 v_C];
Mcub_C = Acub_C\F_C;
Fcub_C = Acub_C*Mcub_C;

Acub_E = [u_E u_E.^2 u_E.^3 v_E];
Mcub_E = Acub_E\F_E;
Fcub_E = Acub_E*Mcub_E;

Acub_CO = [u_CO u_CO.^2 u_CO.^3 v_CO];
Mcub_CO = Acub_CO\F_CO;
Fcub_CO = Acub_CO*Mcub_CO;

% Cubic model parameters
k1_cubic = [Mcub_C(1); Mcub_E(1); Mcub_CO(1)];
k2_cubic = [Mcub_C(2); Mcub_E(2); Mcub_CO(2)];
k3_cubic = [Mcub_C(3); Mcub_E(3); Mcub_CO(3)];
c_cubic = [Mcub_C(4); Mcub_E(4); Mcub_CO(4)];

%% 9. Exponential Voigt model
% F = A*(exp(B*x)-1) + c*v

expModel = @(p,u,v) ...
    exp(p(1)).*expm1(exp(p(2)).*u) + exp(p(3)).*v;

p0 = log([20 1 0.5]);

options = optimset('MaxIter',10000,...
    'MaxFunEvals',10000,'Display','off');

% Control
error_C = @(p) sum((F_C-expModel(p,u_C,v_C)).^2);
Pexp_C = fminsearch(error_C,p0,options);
Fexp_C = expModel(Pexp_C,u_C,v_C);

% Elastase
error_E = @(p) sum((F_E-expModel(p,u_E,v_E)).^2);
Pexp_E = fminsearch(error_E,p0,options);
Fexp_E = expModel(Pexp_E,u_E,v_E);

% Collagenase
error_CO = @(p) sum((F_CO-expModel(p,u_CO,v_CO)).^2);
Pexp_CO = fminsearch(error_CO,p0,options);
Fexp_CO = expModel(Pexp_CO,u_CO,v_CO);

%% 10. Calculate R-squared for all four models

sst_C = sum((F_C-mean(F_C)).^2);
sst_E = sum((F_E-mean(F_E)).^2);
sst_CO = sum((F_CO-mean(F_CO)).^2);

% Standard
R2_standard = [
    1-sum((F_C-F_pred_C).^2)/sst_C;
    1-sum((F_E-F_pred_E).^2)/sst_E;
    1-sum((F_CO-F_pred_CO).^2)/sst_CO];

% Quadratic
R2_quadratic = [
    1-sum((F_C-Fmod_C).^2)/sst_C;
    1-sum((F_E-Fmod_E).^2)/sst_E;
    1-sum((F_CO-Fmod_CO).^2)/sst_CO];

% Cubic
R2_cubic = [
    1-sum((F_C-Fcub_C).^2)/sst_C;
    1-sum((F_E-Fcub_E).^2)/sst_E;
    1-sum((F_CO-Fcub_CO).^2)/sst_CO];

% Exponential
R2_exponential = [
    1-sum((F_C-Fexp_C).^2)/sst_C;
    1-sum((F_E-Fexp_E).^2)/sst_E;
    1-sum((F_CO-Fexp_CO).^2)/sst_CO];

%% 11. Appendix 4 - Compare all four models

AllModelResults = table(Treatment,R2_standard,...
    R2_quadratic,R2_cubic,R2_exponential);

disp('APPENDIX 4: GOODNESS OF FIT')
disp(AllModelResults)

% Average R-squared across treatments
AverageR2 = mean([R2_standard R2_quadratic ...
    R2_cubic R2_exponential]);

disp('Average R2: Standard, Quadratic, Cubic, Exponential')
disp(AverageR2)

%% 12. Table 3 - Improvement in goodness of fit

Improvement = (R2_cubic-R2_standard)*100;

Comparison = table(Treatment,R2_standard,...
    R2_cubic,Improvement);

disp('TABLE 3: IMPROVEMENT IN R2 (PERCENTAGE POINTS)')
disp(Comparison)

%% 13. Table 4 - Compare stiffness and damping

% Effective stiffness at 0.5 mm displacement
x_ref = 0.5;

k_eff_cubic = k1_cubic + 2*k2_cubic*x_ref ...
    + 3*k3_cubic*x_ref^2;

ParameterComparison = table(Treatment,k,c,...
    R2_standard,k_eff_cubic,c_cubic,R2_cubic);

disp('TABLE 4: STANDARD VS CUBIC VOIGT MODEL')
disp(ParameterComparison)

%% 14. Figure 7 - Experimental vs cubic Voigt model

% Control
figure;
plot(u_C,F_C,'b','LineWidth',1);
hold on;
plot(u_C,Fcub_C,'r','LineWidth',1.5);
xlabel('Displacement (mm)');
ylabel('Force (N)');
title('(A) Control: Voigt Model');
legend('Experimental Data','Cubic Voigt Model',...
    'Location','northwest');
grid on;
set(gcf,'Position',[100 100 650 450]);

% Elastase
figure;
plot(u_E,F_E,'b','LineWidth',1);
hold on;
plot(u_E,Fcub_E,'r','LineWidth',1.5);
xlabel('Displacement (mm)');
ylabel('Force (N)');
title('(B) Elastase: Voigt Model');
legend('Experimental Data','Cubic Voigt Model',...
    'Location','northwest');
grid on;
set(gcf,'Position',[100 100 650 450]);

% Collagenase
figure;
plot(u_CO,F_CO,'b','LineWidth',1);
hold on;
plot(u_CO,Fcub_CO,'r','LineWidth',1.5);
xlabel('Displacement (mm)');
ylabel('Force (N)');
title('(C) Collagenase: Voigt Model');
legend('Experimental Data','Cubic Voigt Model',...
    'Location','northwest');
grid on;
set(gcf,'Position',[100 100 650 450]);
