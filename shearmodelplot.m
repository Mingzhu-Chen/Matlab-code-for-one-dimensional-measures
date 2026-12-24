
load all_results.mat

%% 证据比较
Z_all = [results.Z];
Z_all = Z_all(1:18);
cZ_all = [results.c_Pf_hat];cZ_all = cZ_all(1:18);
sigma_logZ_all = sqrt(log(1 + cZ_all.^2));sigma_logZ_all = sigma_logZ_all(1:18);
num_parameters = 1:18;
num_parameters0 = [4, 8, 9, 10, 12, 13, 13, 16, 17, 17, 20, 20, 24, 32, 32, 32, 32, 40, 40, 48,48,56,72,96];

figure( 'Position', [100, 100, 1100, 350]);
% plot(num_parameters,Z_all, 'ko', 'LineWidth', 1.5, 'MarkerSize', 5, 'MarkerFaceColor', 'w');
% hold on;
% % 
errorbar(num_parameters, Z_all, 3*sigma_logZ_all, 'ko', 'LineWidth', 1.5, ...
    'MarkerSize', 2.5, 'MarkerFaceColor', 'w', 'CapSize', 8);hold on

% 标记最高证据值点
[max_evidence, max_idx] = max(Z_all); 
plot(num_parameters(max_idx), max_evidence, 'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'r');

% 标注关键点
text(num_parameters(max_idx), max_evidence-500, sprintf('Optimal: %d parameters', num_parameters0(max_idx)), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 16, 'Color', 'r');

% 图形美化
xlabel('Case ID');
ylabel('Log-evidence');
grid on;
set(gca, 'FontSize', 18);
set(gca,'XTick',1:18,'XTickLabel',1:24);

% 调整坐标范围
xlim([0, 19]);
ylim([min(Z_all)-1000, max(Z_all)+1000]);
%%
Cases = 1:18;
I_y = [4 8 8 8 8 8 8 8 8 8 8 8 8 16 8 8 8 8 16 16 8 8 8 32];
I_x = [0 0 1 1 4 4 1 8 1 8 4 8 8 8 16 16 8 16 16 16 32 32 32 32];
J =   [0 0 0 1 0 1 4 0 8 1 8 4 8 8 8 8 16 16 8 16 8 16 32 32];
d =   [4 8 9 10 12 13 13 16 17 17 20 20 24 32 32 32 32 40 40 48 48 56 72 96];
figure('Position',[100 100 1100 350]);

% 按d值排序
idx = Cases;
data = [I_y(idx)' I_x(idx)' J(idx)'];

% 堆叠柱状图
bar_handle = bar(data, 'stacked');
set(gca,'XTick',1:18,'XTickLabel',Cases(idx));
colormap(lines(3));

% 标注总参数数
for i = 1:18
    text(i, d(i)+4, num2str(d(i)),...
        'HorizontalAlignment','center','FontSize',16);
end

legend({'\itI_u','\itI_v','\itJ'},'Location','northwest');
xlabel('Case ID');
ylabel('Nominal dimension');
grid on;
set(gca, 'FontSize', 18);
ylim([0 50])


%%

%load('a8168boxes.mat','boxes');
load('boxesout_mis5.mat','boxes');
alphaBar_normal(boxes);
ax = gca; hold(ax,'on');

% Prior density (three groups: 8 + 16 + 8)
sigma = [.2*ones(1,8), .3*ones(1,16), .3*ones(1,8)];
N = numel(sigma); yl = ylim(ax);
yg = linspace(yl(1),yl(2),500);
Z = zeros(500,N);
for i = 1:N
    Z(:,i) = normpdf(yg(:),0,sigma(i));
end
Z = Z/max(Z(:));

h = imagesc(ax,[.5 N+.5],yl,Z);
set(ax,'YDir','normal'); h.AlphaData = .35;
cm = [1 1 .99; 1 .98 .88; 1 .95 .72; 1 .90 .50; .96 .78 .20];
colormap(ax,interp1(linspace(0,1,5),cm,linspace(0,1,256)));
uistack(h,'bottom');

% 99% prior credible intervals
z = norminv(.995);
edges = [.5 8.5 24.5 32.5];
bounds = z*[.2 .3 .3];
lc = [.91 .53 .48];

for k = 1:3
    xx = edges(k:k+1); b = bounds(k);
    ht = plot(ax,xx,[b b],'--','Color',lc,'LineWidth',1.1);
    plot(ax,xx,[-b -b],'--','Color',lc,'LineWidth',1.1, ...
        'HandleVisibility','off');
    if k == 1
        hCI = ht;
    else
        ht.HandleVisibility = 'off';
    end
end

% Prior mean and group separators
hm = yline(ax,0,'--','Color',[.85 .25 .20],'LineWidth',1.3);
hm.HandleVisibility = 'off';

sc = [.55 .55 .55];
for x = [8.5 24.5]
    hs = xline(ax,x,'--','Color',sc,'LineWidth',1.1);
    hs.HandleVisibility = 'off';
end

% Text annotations (Times New Roman only)
fn = 'Times New Roman'; fs = 11; tc = [.72 .32 .27];
text(ax,4.5,-bounds(1)-.10, ...
    sprintf('99%% prior: [%.3f, %.3f]',-bounds(1),bounds(1)), ...
    'FontName',fn,'FontSize',fs,'Color',tc, ...
    'HorizontalAlignment','center','VerticalAlignment','top', ...
    'Margin',1);

text(ax,13,bounds(2)+.22, ...
    sprintf('99%% prior: [%.3f, %.3f]',-bounds(2),bounds(2)), ...
    'FontName',fn,'FontSize',fs,'Color',tc, ...
    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'BackgroundColor','w','Margin',1);

text(ax,22.5,.12,'Prior mean = 0', ...
    'FontName',fn,'FontSize',fs,'Color',tc, ...
    'HorizontalAlignment','right', ...
    'BackgroundColor','none');
% Legend
hp = plot(ax,nan,nan,'b-','LineWidth',1.2);
hd = patch(ax,nan,nan,[.98 .88 .55], ...
    'FaceAlpha',.35,'EdgeColor','none');
hg = plot(ax,nan,nan,'--','Color',sc,'LineWidth',1.1);

lgd = legend(ax,[hp hd hCI hg], ...
    {'Posterior box-whisker plot','Prior probability density', ...
     '99% prior credible interval','Parameter group boundary'}, ...
    'Location','northwest','FontName',fn,'FontSize',11);
lgd.Box = 'off'; lgd.AutoUpdate = 'off';

% Final formatting (preserve original axis fonts)
xlim(ax,[.5 N+.5]); ylim(ax,yl);
set(ax,'Layer','top'); box(ax,'on');
grid(ax,'on'); ax.GridAlpha = .12;

% Parameter group labels: I_u, I_v, J
ax = gca;
hold(ax,'on');

groupCenters = [4.5, 16.5, 28.5];
groupLabels = {'\itI_u', '\itI_v', '\itJ'};

yl = ylim(ax);
for k = 1:3
    text(ax, groupCenters(k), -0.25, groupLabels{k}, ...
        'Interpreter', 'tex', ...
        'FontName', 'Times New Roman', ...
        'FontSize', 13, ...
        'FontWeight', 'normal', ...
        'Color', [.25 .25 .25], ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle');
end
%% 1-mac的不确定性
%% 1. FEM calculation
load('a8168boxes.mat','boxes');
Nmod_fem = 15;Nchl = 32; 
ind_chl_fem = [25 43 49 67 73 91 97 115 121 139 145 163 169 187 26 44 50 68 74 92 98 116 122 140 146 164 170 188 193 211 194 212]; % x y
 ind_chl_dat = 1:32;
Npos = size(boxes,2);
f_pos = zeros(Nmod_fem,Npos);
PHI_pos = zeros(Nchl,Nmod_fem,Npos);
% parfor ipos = 1:Npos
%     fem = FEM_4CSM_v2;
%     fem = FEMUpt_4CSM_v02(fem,boxes(:,ipos));
%     [f_tmp,PHI_tmp] = fem.L_Slv_Mod(1:Nmod_fem);
%     f_pos(:,ipos) = f_tmp;
%     PHI_pos(:,:,ipos) = PHI_tmp(ind_chl_fem,:);
% end
load('FEM_results.mat','f_pos','PHI_pos');
f_cov = std(f_pos,0,2)./mean(f_pos,2);
PHI_res = phi(ind_chl_dat,:);
PHI_res = PHI_res./sqrt(sum(abs(PHI_res).^2,1));
Ngroup = 10;
MAC_all = zeros(Ngroup,Npos);
FDR_all = zeros(Ngroup,Npos);
%% 3. Calculate 1-MAC and FDR for all samples
for ipos = 1:Npos
    PHI_current = PHI_pos(:,:,ipos);
    PHI_current = PHI_current./sqrt(sum(abs(PHI_current).^2,1));
    f_current = f_pos(:,ipos);
    MAC_current = zeros(12,1);
    FDR_current = zeros(12,1);
    for i = 1:12
        phi1 = PHI_res(:,i);
        phi2 = PHI_current(:,i);
        MAC_current(i) = abs(phi1'*phi2)^2/real((phi1'*phi1)*(phi2'*phi2));
        FDR_current(i) = abs(f(i)-f_current(i))/abs(f(i))*100;
    end
    cos45 = cos(subspace(PHI_res(:,4:5),PHI_current(:,4:5)));
    cos910 = cos(subspace(PHI_res(:,9:10),PHI_current(:,9:10)));
    MAC_final = [MAC_current(1:3);cos45;MAC_current(6:8);cos910;MAC_current(11:12)];
    FDR_final = [FDR_current(1:3);mean(FDR_current(4:5));FDR_current(6:8);mean(FDR_current(9:10));FDR_current(11:12)];
    MAC_all(:,ipos) = 1-MAC_final;
    FDR_all(:,ipos) = FDR_final;
end
%% 4. Mean and uncertainty
MAC_mean = mean(MAC_all,2);
MAC_std = std(MAC_all,0,2);
FDR_mean = mean(FDR_all,2);
FDR_std = std(FDR_all,0,2);
%% 5. Display results
mode_labels = {'1','2','3','4-5','6','7','8','9-10','11','12'};
Results = table(mode_labels(:),MAC_mean,MAC_std,FDR_mean,FDR_std, ...
    'VariableNames',{'Mode','Mean_1MAC','Std_1MAC','Mean_FDR','Std_FDR'});
disp(Results);
%% 6. Errorbar plot
x = 1:Ngroup;
%% Data
modes = {'1','2','3','4,5','6','7','8','9,10','11','12'};
FDR_before = [1.591 3.978 4.229 3.641 4.295 4.040 4.731 0.017 11.737 2.762]/100;
MAC_before = [0.002 0.005 0.011 0.012 0.041 0.069 0.159 0.062 0.057 0.016];
FDR_after = FDR_mean(:)'/100;
FDR_error = FDR_std(:)'/100;
MAC_after = MAC_mean(:)';
MAC_error = MAC_std(:)';
%% Common settings
C = lines(3);
x = 1:length(modes);
barWidth = 0.35;
%% Figure 1: Relative frequency error
figure('Position',[100 100 700 400]);
hold on
bar(x-barWidth/2,FDR_before,barWidth,'FaceColor',C(3,:));
bar(x+barWidth/2,FDR_after,barWidth,'FaceColor',C(1,:));
errorbar(x+barWidth/2,FDR_after,2*FDR_error,'k.','LineWidth',1.2,'CapSize',8,'HandleVisibility','off');
hold off
set(gca,'XTick',x,'XTickLabel',modes,'FontSize',16);
xlabel('Mode','FontSize',16);ylim([0 0.12]);

ylabel('Relative frequency error','FontSize',16);
legend({'Before update','After update'},'Location','northwest');
grid on
box on
%% Figure 2: 1-MAC
figure('Position',[100 100 700 400]);
hold on
bar(x-barWidth/2,MAC_before,barWidth,'FaceColor',C(3,:));
bar(x+barWidth/2,MAC_after,barWidth,'FaceColor',C(1,:));
errorbar(x+barWidth/2,MAC_after,2*MAC_error,'k.','LineWidth',1.2,'CapSize',8,'HandleVisibility','off');
hold off
set(gca,'XTick',x,'XTickLabel',modes,'FontSize',16);
xlabel('Mode','FontSize',16);
ylabel('1-MAC Value','FontSize',16);
legend({'Before update','After update'},'Location','northwest');
grid on
box on
ylim([0 max(0.2,max(MAC_after+MAC_error)*1.1)]);

%%
load('all_xandl.mat', 'results');
colors = lines(24);

%% slf
figure('Position', [100, 100, 680, 500]); 
for j = 1:4:24
    xint = [results(j).xint];
    Ltotal = [results(j).Ltotal];
    if j == 19
        Ltotal = Ltotal(4:end);
    end
    Ltotal = flip(Ltotal);
    xint = flip(xint);
    plot(xint,Ltotal, 'Color', colors(j,:));hold on
end
set(gca, 'FontSize', 18); 
xlabel('\it{X}');
ylabel('ln\it{L(x)}')
legend_labels = {'d = 4', 'd = 8', 'd = 9', 'd = 10', 'd = 12', ...
                 'd = 13', 'd = 13', 'd = 16', 'd = 17', 'd = 17', ...
                 'd = 20', 'd = 20', 'd = 24', 'd = 32', 'd = 32', ...
                 'd = 32', 'd = 32', 'd = 40', 'd = 40', 'd = 48',...
                 'd = 48','d = 56','d = 72','d = 96',};
% Add legend to dummy axes
legend(legend_labels, 'FontSize', 14, 'Location', 'eastoutside', 'NumColumns', 2);

lines = findobj(gca, 'Type', 'Line');
for i = 1:length(lines)
    lines(i).LineWidth = 1; 
end
grid on;

%%
load('all_xandl.mat', 'results');
nCase = 4;
C = lines(nCase);
C(3,:) = [0.00 0.60 0.25];  % Case 16: green
LS = {'-','--','-.',':'};
figure
hold on;
for k = 1:length(plot_ids)
    j = plot_ids(k);
    xint = results(j).xint;
    Ltotal = results(j).Ltotal;
    xint = flip(xint);
    Ltotal = flip(Ltotal);
    plot(xint, -Ltotal, ...
        'Color', C(k,:), ...
        'LineStyle', LS{k}, ...
        'LineWidth', 1.6, ...
        'DisplayName', sprintf('Case %d', j));
end
set(gca,'FontSize',18);
xlabel('\itX','FontSize',20);
ylabel('\itY','FontSize',20);
legend('show','Location','best','FontSize',18);
grid on;
box on;
ylim([0 350000])
ylim([200000 350000])

%% new fpf
%%
legend_labels1 = {'\itd \rm= 4', '\itd \rm= 8', '\itd \rm= 9', '\itd \rm= 10', '\itd \rm= 12', ...
                  '\itd \rm= 13', '\itd \rm= 13', '\itd \rm= 16', '\itd \rm= 17', '\itd \rm= 17', ...
                  '\itd \rm= 20', '\itd \rm= 20', '\itd \rm= 24', '\itd \rm= 32', '\itd \rm= 32', ...
                  '\itd \rm= 32', '\itd \rm= 32', '\itd \rm= 40', '\itd \rm= 40', '\itd \rm= 48', ...
                  '\itd \rm= 48', '\itd \rm= 56', '\itd \rm= 72', '\itd \rm= 96'};

%plot_ids = [3 8 13 15 23];
plot_ids = [1 4 16];
figure('Position',[100,100,780,400]);
hold on
plis = [1800 800 -1200 -1200 1200];
plus = [-20 5 -50 -200 -50];

line_styles = {'-','--',':','-','-.'};

for k = 1:length(plot_ids)

    j = plot_ids(k);
    xint = [results(j).xint];
    Ltotal = [results(j).Ltotal];
    if j == 19
        Ltotal = Ltotal(4:end);
    end
    xint = flip(xint);
    Ltotal = flip(Ltotal);
    W = -log(xint);
    Y = -Ltotal;
    plot(W,Y,...
        'Color',colors(k,:),...
        'LineStyle',line_styles{k},...
        'LineWidth',2,...
        'DisplayName',sprintf('Case %d',j));
    idx = 5;
    text(W(idx)+plus(k),...
         Y(idx)+plis(k),...
         legend_labels1{j},...
         'Color',colors(k,:),...
         'FontSize',17,...
         'FontWeight','bold');
end
set(gca,'FontSize',18)
xlabel('\itW')
ylabel('\itY')
box on
ylim([2.25e5 2.45e5])
grid on
legend('show','Location','best')



%% y = -lnL + lnZ, 详见xlnl 和wlnx0603
%% de
load all_results.mat

data2 = [4, 8, 9, 10, 12, 13, 13, 16, 17, 17, 20, 20, 24, 32, 32, 32, 32, 40, 40, 48,48,56,72,96];
data1 = [results.de_bin];data1(15) = 54;
figure('Position', [100, 100, 1300, 300]); 

% Create grouped bar chart
bar([data1; data2]', 'grouped');
h = bar([data1; data2]', 'grouped');

% 修改颜色（h(1) 是 data1 的柱子，h(2) 是 data2 的柱子）
h(1).FaceColor = [0.2, 0.6, 0.3]; % 绿色
h(2).FaceColor = [0.6, 0.7, 0.9]; % 蓝色
% Customize the plot
xlabel('Case ID');
ylabel('Dimension');
legend('Effective', 'Nominal', 'Location', 'northwest');
grid on;
xticks(1:18);
xlim([0 18.5])
% Optional: Adjust y-axis limits if needed
ylim([0, 60]);
set(gca, 'FontSize', 18);

%%
clear; clc; close all;
%% Data
modes = {'1','2','3','4,5','6','7','8','9,10','11','12'};
% Figure 1
FDR_before = [1.591 3.978 4.229 3.641 4.295 4.040 4.731 0.017 11.737 2.762]/100;
FDR_after  = [0.261	0.326	0.054	1.7145	0.159	0.274	0.108	1.645	0.176	2.789]/100;

% Figure 2
MAC_before = [0.002 0.005 0.011 0.012 0.041 0.069 0.159 0.062 0.057 0.016];
MAC_after  = 1-[0.998940193	0.998653763	0.998528508	0.996329423	0.997185393	0.999273054	0.999108518	0.994788933	0.994157775	0.978382938];

%% Common settings
C = lines(3);
x = 1:length(modes);
barWidth = 0.35;

figure('Position',[100 100 700 400]);
hold on
bar(x-barWidth/2,FDR_before,barWidth,...
    'FaceColor',C(3,:));
bar(x+barWidth/2,FDR_after,barWidth,...
    'FaceColor',C(1,:));
hold off
set(gca,'XTick',x,...
        'XTickLabel',modes,...
        'FontSize',16);
xlabel('Mode','FontSize',16);
ylabel('Relative frequency error','FontSize',16);
legend({'Before update',...
        'After update'},...
        'Location','northwest');
grid on
box on

%% Figure 2: 1-MAC

figure('Position',[100 100 700 400]);
hold on

bar(x-barWidth/2,MAC_before,barWidth,...
    'FaceColor',C(3,:));

bar(x+barWidth/2,MAC_after,barWidth,...
    'FaceColor',C(1,:));

hold off

set(gca,'XTick',x,...
        'XTickLabel',modes,...
        'FontSize',16);

xlabel('Mode','FontSize',16);
ylabel('1-MAC Value','FontSize',16);

legend({'Before update',...
        'After update'},...
        'Location','northwest');
grid on
box on
ylim([0 0.2]);

%%

%% Figure 1: X - ln L
load('all_xandl.mat', 'results');
%% Figure 2: W - Y

plot_ids = [1 4 13 15];
d_values = [4 10 24 32];

% Unified colors and line styles
C = lines(4);
C(3,:) = [0.00 0.60 0.25];
LS = {'-', '--', '-.',':'};

figure('Color','w','Position',[100,100,750,380]);
hold on;

% Text annotation offsets
plis = [1500 1200 -1200 -1200];
plus = [-2 -5 -10 -20 ];
for k = 1:length(plot_ids)

    j = plot_ids(k);

    xint = results(j).xint;
    Ltotal = results(j).Ltotal;

    xint = flip(xint);
    Ltotal = flip(Ltotal);

    W = -log(xint);
    Y = -Ltotal;

    plot(W,Y, ...
        'Color',C(k,:), ...
        'LineStyle',LS{k}, ...
        'LineWidth',1.6, ...
        'DisplayName',sprintf('Case %d',j));

    % Dimension annotation
    idx = 5;
    text(W(idx)+plus(k), ...
         Y(idx)+plis(k), ...
         sprintf('\\itd = %d',d_values(k)), ...
         'Color',C(k,:), ...
         'FontSize',17);
end

set(gca,'FontSize',18);
xlabel('\itW','FontSize',20);
ylabel('\itY','FontSize',20);

ylim([2.25e5 2.45e5]);

legend('show','Location','best','FontSize',14);
grid on;
box on;

%% wlnx ylnl
%%
clear; clc;
load('density_plotdata2.mat');

sel = [1 4 13 15]; nCase = 4;
C = lines(nCase);
C(3,:) = [0.00 0.60 0.25];  % Case 16: green
CH = 0.65*C;LS = {'-','--','-.',':'};
G = [D.G]; ab = [D.ab];
XL = G-ab; XR = G+ab;

for fig = 1:2
    figure('Color','w','Position',[100 100 850 300]); hold on;
    h = gobjects(nCase,1); xx = cell(nCase,1); pp = cell(nCase,1);
    EE = zeros(nCase,1);

    for i = 1:nCase
        if fig==1
            x = D(i).wGrid(:); p = D(i).pW(:);
        else
            x = -D(i).yGrid(:)-D(i).Z; p = D(i).pY(:);
        end
        valid = isfinite(x) & isfinite(p);
        x = x(valid); p = p(valid);
        [x,id] = sort(x); p = p(id);
        xx{i} = x; pp{i} = p;

        h(i) = plot(x,p,'Color',C(i,:),'LineStyle',LS{i}, ...
            'LineWidth',1.6,'DisplayName',sprintf('Case %d',sel(i)));
        EE(i) = trapz(x,x.*p)/trapz(x,p);

        [~,m] = max(p);
        dx = ab(i)/3 - 2*(i==4);
        text(x(m)+dx,p(m),sprintf('\\itd\\rm = %d',D(i).d), ...
            'Color',C(i,:),'FontSize',12);
    end

    dy = 0.06*diff(ylim); cap = 0.018*diff(ylim);

    for i = 1:nCase
        x = xx{i}; p = pp{i};
        a = XL(i); b = XR(i); idx = x>=a & x<=b;
        if any(idx), yh = max(p(idx))+dy;
        else, yh = max(p)+dy; end

        hc = CH(i,:);  % darker color for HPS

        % HPS bracket and boundaries
        plot([a b],[yh yh],'-','Color',hc,'LineWidth',1.3,'HandleVisibility','off');
        for v = [a b]
            plot([v v],[0 yh+cap],'--','Color',hc, ...
                'LineWidth',0.9,'HandleVisibility','off');
            plot([v v],[yh-cap yh+cap],'-','Color',hc, ...
                'LineWidth',1.1,'HandleVisibility','off');
        end
        text((a+b)/2,yh+0.015,'HPS','Color',hc,'FontSize',10, ...
            'FontName','Times New Roman','FontWeight','bold', ...
            'HorizontalAlignment','center');

        % HPS center G
        plot([G(i) G(i)],[0 yh],'--','Color',hc, ...
            'LineWidth',1.1,'HandleVisibility','off');

        % Expectation: same color as PDF
        plot([EE(i) EE(i)],[0 yh],':','Color',C(i,:), ...
            'LineWidth',1.4,'HandleVisibility','off');

        if fig==1
            lab = 'E(\itW)'; yf = 0.13;
        else
            lab = '-E(\itY)-\rmln\itz'; yf = 0.18;
        end
        text(EE(i)+(fig==2),yf*yh,lab,'Color',C(i,:), ...
            'FontSize',9,'HorizontalAlignment','center');
    end

    if fig==1
        xlabel('\it{W}','FontSize',16);
        ylabel('PDF \it{p_W(w)}','FontSize',18);
        ylim([0 0.35]);
    else
        xlabel('-\itY-\rmln\itz\rm','FontSize',16);
        ylabel('PDF \it{p_Y(y)}','FontSize',18);
        ylim([0 0.45]);
    end

    xlim([0 145]);
    set(gca,'FontSize',14);
    legend(h,'Location','northeast');
    grid on; box on;
end

