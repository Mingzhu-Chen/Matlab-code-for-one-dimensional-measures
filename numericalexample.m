%% Numerical example
% MATLAB script for the numerical example presented in the accompanying paper.
% This script evaluates the SLF, probability density functions, information gain,
% and HPS intervals, and generates the corresponding numerical figures.
clear; close all
%% Parameters
figure; hold on
%% k = 3
k = 3;
sigma_bar = 0.01;
lnX = -150:0.5:0;
logL = -0.5/sigma_bar^2 .* exp(lnX).^(2/k);
L = exp(logL);
plot(exp(lnX),L,...
    'k-','LineWidth',2);
%% k = 50
k = 50;
logL = -0.5/sigma_bar^2 .* exp(lnX).^(2/k);
L = exp(logL);
plot(exp(lnX),L,...
    'k--','LineWidth',2);
xlabel('FPF \itX\rm ');
ylabel('SLF \itL\rm ');
set(gca,'XScale','log');
set(gca,'YScale','log');
xticks([1e-100, 1e-80, 1e-60, 1e-40, 1e-20, 1e0]);
grid on
box on
set(gca,'FontSize',18);
legend({'\itd = \rm3','\itd = \rm50'},...
       'Location','southwest',...
       'FontSize',18);
%% Parameters
k_list = [3 50];
line_styles = {'k-', 'k--'};
figure; hold on; box on; grid on;
for i = 1:length(k_list)
    k = k_list(i);
    Y = linspace(0, 6*k, 5000);
    pY = 1/gamma(k/2) .* Y.^(k/2 - 1) .* exp(-Y);
    plot(Y, pY, line_styles{i}, 'LineWidth', 2, ...
        'DisplayName', ['\itd =\rm ' num2str(k)]);
end
plot([15 45], [0 0], 'k-', 'LineWidth', 2, ...
    'HandleVisibility', 'off');xlim([0 45])
ylim([0 0.5])
xlabel('\itY');
ylabel('PDF \itp_Y(y)');
legend('Location','best');
set(gca,'FontSize',18);
figure; hold on; box on; grid on;
for i = 1:length(k_list)
    k = k_list(i);
    lnZ = gammaln(k/2 + 1) + (k/2)*log(2*sigma_bar^2);
    W = linspace(0, 200, 5000);
    X = exp(-W);
    logL = -0.5/sigma_bar^2 .* X.^(2/k);
    pW = exp(-lnZ - W + logL);
    plot(W, pW, line_styles{i}, 'LineWidth', 2, ...
        'DisplayName', ['\itd =\rm ' num2str(k)]);
end
xlim([0 150])
ylim([0 0.4])
xlabel('\itW');
ylabel('PDF \itp_W(w)');
legend('Location','best');
set(gca,'FontSize',18);
k = 50;
lnX = -800:0.5:0;
logL = -0.5/sigma_bar^2 .* exp(lnX).^(2/k);
figure; plot(lnX,logL,'k-','LineWidth',2); xlabel('ln \itX'); ylabel('ln \itL(X)'); grid on; set(gca,'FontSize',18);
%% Parameters
k = 50;                 % effective dimension d
lnX = -800:0.5:0;
%% Evidence & SLF & Information gain
lnZ = gammaln(k/2 + 1) + (k/2)*log(2*sigma_bar^2);
logL = -0.5/sigma_bar^2 .* exp(2*lnX/k);
L = exp(logL);
G = -k/2 - lnZ;
%% Figure 3: HPS in xi = Y
Y = -logL;
pY = 1/gamma(k/2) .* Y.^(k/2-1) .* exp(-Y);
xi = Y ; [xi,idx] = sort(xi); pXi = pY(idx);
peak = max(pXi); muXi = k/2 ;
abXi = [-G-3*sqrt(k/2)-lnZ, -G+3*sqrt(k/2)-lnZ];
figure;
plot(xi,pXi,'k-','LineWidth',2); hold on;
ylim([0 peak*1.35]);
xlim([-G-6*sqrt(k/2)-lnZ, -G+6*sqrt(k/2)-lnZ]);
plot(abXi,[peak*1.12 peak*1.12],'r-','LineWidth',2);
plot([abXi(1) abXi(1)], [0 peak*1.12],  'Color',[1 0.6 0.6],  'LineStyle','--', 'LineWidth',1.1);
plot([abXi(2) abXi(2)],[0 peak*1.12],  'Color',[1 0.6 0.6],  'LineStyle','--', 'LineWidth',1.1);
plot([-G-lnZ -G-lnZ ],[0 peak*1.12], ...
     '--','Color',[0.8 0 0],'LineWidth',1.1);
plot([muXi muXi],[0 peak*1.12],'-.','Color',[0.3 0.8 0.3],'LineWidth',1.1);
text(-G-lnZ,peak*1.18,'HPS','Color',[0.6 0 0],'HorizontalAlignment','center','FontSize',18);
text(-G-lnZ- 1.8*sqrt(k/2), peak*0.2, '-\itG-\rmln\itz', ...
     'Color',[0.6 0 0], ...
     'FontSize',16);
text(muXi + 0.25*sqrt(k/2), peak*0.20, 'E[\itY\rm]', ...
     'Color',[0 0.5 0], ...
     'FontSize',16);
xlabel('\itY');
ylabel('PDF {\itp_Y(y)}');
grid on;
set(gca,'FontSize',18);
%% Figure 4: HPS in W = -lnX
W = -lnX;
logpW = -lnZ - W - exp(-2*W/k)/(2*sigma_bar^2);
pW = exp(logpW);
[W,idx] = sort(W);
pW = pW(idx);
pW = pW ./ trapz(W,pW);
a = k/2;
% Information gain
G = -a - lnZ;
% Exact E[W]
muW = -a * (log(2*sigma_bar^2) + psi(a));
% Exact Var[W]
varW = a^2 * psi(1,a);
sdW = sqrt(varW);
% HPS centered at G
abW = [G - 3*sdW, G + 3*sdW];
peak = max(pW);
figure;
plot(W,pW,'k-','LineWidth',2); hold on; box on;
xlim([G - 6*sdW, G + 6*sdW]);
ylim([0 peak*1.35]);
% HPS interval centered at G
plot(abW,[peak*1.12 peak*1.12],'r-','LineWidth',2);
plot([abW(1) abW(1)],[0 peak*1.12],'Color',[1 0.6 0.6],  'LineStyle','--', 'LineWidth',1.1);
plot([abW(2) abW(2)],[0 peak*1.12],'Color',[1 0.6 0.6],  'LineStyle','--', 'LineWidth',1.1);
% HPS center G
plot([G G],[0 peak*1.12], ...
     '--','Color',[0.8 0 0],'LineWidth',1.1);
% Exact mean E[W]
plot([muW muW],[0 peak*1.12], ...
     '-.','Color',[0.3 0.8 0.3],'LineWidth',1.1);
text(G,peak*1.18,'HPS', ...
     'Color',[0.6 0 0], ...
     'HorizontalAlignment','center', ...
     'FontSize',18);
text(G - 0.8*sdW, peak*0.2, '\itG', ...
     'Color',[0.6 0 0], ...
     'FontSize',16);
text(muW + 0.25*sdW, peak*0.20, 'E[\itW\rm]', ...
     'Color',[0 0.5 0], ...
     'FontSize',16);
xlabel('\itW');
ylabel('PDF {\itp_W(w)}');
grid on;
set(gca,'FontSize',18);
%% Figure: HPS evolution in Y-coordinate
sigma_bar = 0.01;
ks = 1:1000;
centerY = ks/2;
sdY = sqrt(ks/2);
AY_L = centerY - 3*sdY;
AY_R = centerY + 3*sdY;
figure; hold on; box on;
fill([ks fliplr(ks)], ...
     [AY_R fliplr(AY_L)], ...
     [1 0.75 0.75], ...
     'EdgeColor','none', ...
     'FaceAlpha',0.45);
plot(ks, AY_L, 'r--', 'LineWidth', 1.8);
plot(ks, AY_R, 'r--', 'LineWidth', 1.8);
plot(ks, centerY, 'r-', 'LineWidth', 2);
xlabel('Dimension \itd');
ylabel('HPS in \itY');
('Y');
legend('\itA_\epsilon^Y', ...
       '', ...
       '', ...
       'E[\itY\rm]=-\itG-\rmln\itz', ...
       'Location','northwest');
grid on;
set(gca,'FontSize',18);
%% 6: HPS evolution and CV
ks = 1:1000;
G_list = zeros(size(ks)); sd_list = zeros(size(ks)); cv_list = zeros(size(ks));
for ii = 1:length(ks)
    kk = ks(ii);
    lnZk = gammaln(kk/2+1) + (kk/2)*log(2*sigma_bar^2);
    G_list(ii) = -kk/2 - lnZk;
    sd_list(ii) = sqrt(kk/2);
    cv_list(ii) = sd_list(ii)/G_list(ii);
end
figure;
plot(ks,cv_list,'k-','LineWidth',2);
xlabel('Dimension \itd');
ylabel('Coefficient of variation');
grid on; set(gca,'FontSize',18);
set(gca,'YScale','log')
yticks([0.02 0.03 0.05 0.07 0.10 0.15])
yticklabels({'0.02','0.03','0.05','0.07','0.10','0.15'})
%% Figure 7: Comparison between exact A_W and approximate A'_W
ks = 1:1000;
AW_L  = zeros(size(ks));
AW_R  = zeros(size(ks));
AWp_L = zeros(size(ks));
AWp_R = zeros(size(ks));
center_AW  = zeros(size(ks));
center_AWp = zeros(size(ks));
for ii = 1:length(ks)
    k = ks(ii);
    a = k/2;
    lnZ = gammaln(a + 1) + a * log(2*sigma_bar^2);
    G = -a - lnZ;
    AW_L(ii) = G + log(a) + 4.5 - 3*sqrt(a);
    AW_R(ii) = G + log(a) + 4.5 + 3*sqrt(a);
    AWp_L(ii) = G + log(a) + 0.5 - 3*sqrt(a + 0.5);
    AWp_R(ii) = G + log(a) + 0.5 + 3*sqrt(a + 0.5);
    center_AW(ii)  = G + log(a) + 4.5;
    center_AWp(ii) = G + log(a) + 0.5;
end
figure; hold on; box on;
fill([ks fliplr(ks)], ...
     [AW_R fliplr(AW_L)], ...
     [1 0.75 0.75], ...
     'EdgeColor','none', 'FaceAlpha',0.45);
fill([ks fliplr(ks)], ...
     [AWp_R fliplr(AWp_L)], ...
     [0.6 0.7 1], ...
     'EdgeColor','none', 'FaceAlpha',0.35);
% Boundaries
plot(ks, AW_L,  'r--', 'LineWidth',1.5);
plot(ks, AW_R,  'r--', 'LineWidth',1.5);
plot(ks, AWp_L, 'b--', 'LineWidth',1.5);
plot(ks, AWp_R, 'b--', 'LineWidth',1.5);
% Centers
plot(ks, center_AW,  'r-', 'LineWidth',2);
plot(ks, center_AWp, 'b-', 'LineWidth',2);
xlabel('Dimension \itk');
ylabel('HPS in \itW');
legend('\itA_\epsilon^W', ...
       '\itA_\epsilon', '',  '',  '', '', ...
       '\itG-\rmln\itp_w\rm(\itW\rm)', ...
       '\itG', ...
       'Location','northwest');
ylim([0 1500])
grid on;
set(gca,'FontSize',16);
%% Figure 7: Comparison between exact A_W and approximate A'_W (revised)
ks = 1:1000;
AW_L  = zeros(size(ks));
AW_R  = zeros(size(ks));
AWp_L = zeros(size(ks));
AWp_R = zeros(size(ks));
center_AW  = zeros(size(ks));
center_AWp = zeros(size(ks));
for ii = 1:length(ks)
    k = ks(ii);
    a = k/2;
    lnZ = gammaln(a + 1) + a * log(2*sigma_bar^2);
    G = -a - lnZ;
    AW_L(ii) = G + log(a) + 4.5 - 3*sqrt(a);
    AW_R(ii) = G + log(a) + 4.5 + 3*sqrt(a);
    AWp_L(ii) = G - 3*sqrt(a + 0.5);
    AWp_R(ii) = G + 3*sqrt(a + 0.5);
    center_AW(ii)  = G + log(a) + 4.5;
    center_AWp(ii) = G ;
end
figure; hold on; box on;
fill([ks fliplr(ks)], ...
     [AW_R fliplr(AW_L)], ...
     [1 0.75 0.75], ...
     'EdgeColor','none', 'FaceAlpha',0.45);
fill([ks fliplr(ks)], ...
     [AWp_R fliplr(AWp_L)], ...
     [0.6 0.7 1], ...
     'EdgeColor','none', 'FaceAlpha',0.35);
% Boundaries
plot(ks, AW_L,  'r--', 'LineWidth',1.5);
plot(ks, AW_R,  'r--', 'LineWidth',1.5);
plot(ks, AWp_L, 'b--', 'LineWidth',1.5);
plot(ks, AWp_R, 'b--', 'LineWidth',1.5);
% Centers
plot(ks, center_AW,  'r-', 'LineWidth',2);
plot(ks, center_AWp, 'b-', 'LineWidth',2);
xlabel('Dimension \itd');
ylabel('HPS in \itW');
legend('\itA_\epsilon^W', ...
       '\itA_\epsilon', '',  '',  '', '', ...
       'E[\itW\rm]', ...
       '\itG', ...
       'Location','northwest');
ylim([0 1500])
grid on;
set(gca,'FontSize',16);
%% Figure 8: relative difference between two HPS centers
rel_center_diff = abs(center_AW - center_AWp) ./ center_AW ;
figure; hold on; box on;
plot(ks, rel_center_diff, 'k-', 'LineWidth',2);
xlabel('Dimension \itd');
ylabel('|\itG-\rmE(\itW\rm)|/\itG');
grid on;
set(gca,'FontSize',18);
set(gca, 'YScale', 'log');
