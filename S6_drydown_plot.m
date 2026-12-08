% S6_drydown_plot.m: plot the extraction of dry-down soil moisture, and use
%                    part of them as an example.
%
%  
% SYNTAX [output] =
% S6_drydown_plot(tt,sm_outputs,idx_drydn,gpm_p,lb,p1,p2,phi,a1,a2,savefigbool,output_folder)
%
%
% inputs: tt: utc time series with a time step of targeted deltaT (n * 1)
%         sm_outputs: [soil moisture, category indicator, dry-down order]; 
%                     (n * 3)
%         idx_drydn: row index of dry-down soil moisture (k * 1)
%         gpm_p: time series of precipitation (n * 1)
%         lb: a matrix of dry-down soil moisture and their losses (m * 2)
%         p1: min dry-down soil moisture (1 * 1)
%         p2: max dry-down soil moisture (1 * 1)
%         phi: porosity (1 * 1)
%         a1: alpha value obtained using quantile regression (1 * 1)
%         a2: alpha value obtained using lowess regression (0.65) (1 * 1)
%         savefigbool: a boolean index to save figure or not: save (1)
%         output_folder: the pathway to save the figure
%
%
% output: output: nan;
%
%
% Runze Zhang, 08/2024
%
%






function [output] = S6_drydown_plot(tt,sm_outputs,idx_drydn,gpm_p,lb,p1,p2,phi_p,a1,a2,savefigbool,output_folder)

%% S0. Locate the best time interval to display dry-down soil moisture across non-drydown ones
output = nan;

window_size = 100;
numFours = zeros(size(sm_outputs,1) - window_size + 1,1);

for i = 1:size(sm_outputs,1) - window_size + 1

    window_sm_dd = sm_outputs(i:i+window_size-1,2);
    numFours(i) = sum(window_sm_dd==4);
end

[~, maxFours] = max(numFours);

%% S1. Figure plotting

f1 = figure('color','w','Position',[3.554000000000000e+02,94.600000000000010,1024,6.104000000000000e+02],'Visible','on');

% subplot 1
f11 = subplot(2,5,[1,2,3]);
set(f11, 'Position',[0.08 0.58 0.47 0.34]);
ax11 = gca;
ax11.YAxis(1).Color = 'k';

plot(tt,sm_outputs(:,1),'o','MarkerEdgeColor','k','MarkerFaceColor','b');
hold on;
plot(tt,fillmissing(sm_outputs(:,1),'linear'),'k--');   % guide line (fillgaps in the original)
plot(tt(idx_drydn),sm_outputs(idx_drydn,1),'o','MarkerEdgeColor','k','MarkerFaceColor','r');

ylim([-0.1,0.5]);
yticks([0,0.2,0.4,0.5]);
ylabel('SM (m^3/m^3)');

yyaxis right;
ax11.YAxis(2).Color = 'k';
b1 = bar(tt,gpm_p);
b1(1).BarWidth = 1.5;
b1(1).FaceColor = 'b';

ylim([0, 150]);
yticks([0, 50, 100, 150]);
ylabel('P (mm/day)');
xlim([tt(maxFours),tt(maxFours+window_size-1)]);
title('(a)','FontSize',12,'FontWeight','bold');

ax11.XAxis.LineWidth = 1.2;
ax11.YAxis(1).LineWidth = 1.2;
ax11.YAxis(1).FontSize = 12;
ax11.YAxis(2).LineWidth = 1.2;
ax11.YAxis(2).FontSize = 12;
ax11.XAxis.FontSize = 12;

% subplot 2
f12 = subplot(2,5,[4,5]);
set(f12,'Position',[0.67 0.58 0.29 0.34]);
N1 = max(sm_outputs(:,3));
N2 = size(N1,1);

for i = 1:N1

    idx_drydn_seg = find(sm_outputs(:,3)==i);
    sm_drydn_seg = sm_outputs(idx_drydn_seg,1);

    tt_drydn_seg = tt(idx_drydn_seg,1);
    tt_drydn_seg = days(tt_drydn_seg - tt_drydn_seg(1));
    N2(i) = ceil(tt_drydn_seg(end));

    plot(tt_drydn_seg,sm_drydn_seg,'o','MarkerEdgeColor','k','MarkerFaceColor','r');
    hold on;
    plot(tt_drydn_seg,sm_drydn_seg,'k-');
end

ylim([0,0.5]); 
yticks([0,0.2,0.4,0.5]);  
ylabel('SM (m^3/m^3)');
xlim([0,max(N2)]);
xlabel('Day');

ax12 = gca;
title('(b)','FontSize',12,'FontWeight','bold');
ax12.XAxis.LineWidth = 1.2;
ax12.YAxis.LineWidth = 1.2;
ax12.YAxis.FontSize = 12;
ax12.XAxis.FontSize = 12;

% subplot 3
f13 = subplot(2,5,[6,7,8,9]);
set(f13,'Position',[0.08 0.11 0.60 0.34]);

% plot auxiliary lines
loss_max = 0.3;
yy = (-0.01:0.01:loss_max).';
p1x = ones(size(yy,1),1).*p1;
p2x = ones(size(yy,1),1).*p2;
phx = ones(size(yy,1),1).*phi_p;

plot(p1x,yy,'k--');
hold on;
plot(p2x,yy,'k--');
plot(phx,yy,'k--');

k1 = scatter(lb(:,2),lb(:,5),'o','MarkerEdgeColor','k','MarkerFaceColor','r');
k1.MarkerFaceAlpha = 0.4;

% plot regressed segment B lines
lw = 2;
k2 = plot(lb(:,2),lb(:,6),'k-','LineWidth',lw);
k3 = plot(lb(:,2),lb(:,7),'b-','LineWidth',lw);

% plot segment A 
plot([0.02;p1],[0;lb(1,6)],'k-','LineWidth',lw);
plot([0.02;p1],[0;lb(1,7)],'b-','LineWidth',lw);

% plot segment C
C1 = lb(end,6) + a2.*(phi_p - p2);
C2 = lb(end,7) + a1.*(phi_p - p2);

plot([p2;phi_p], [lb(end,6);C1],'k-','LineWidth',lw);
plot([p2;phi_p], [lb(end,7);C2],'b-','LineWidth',lw);

ylim([-0.01,0.25]);
yticks([0,0.1,0.2]);
ylabel('Loss (m^3/m^3)/day');

xticks([0.02,0.1,0.2,0.3,0.4,0.5]);
xlim([0.02,0.5]); xlabel('SM (m^3/m^3)');

legend([k1,k2,k3],'SMAP dry-downs Loss','LOWESS-based Loss','Quantile-regression-based Loss','fontsize',12,'fontweight','bold',...
    'Position',[0.8,0.215,0.08,0.15]);
ax13 = gca;
title('(c)','FontSize',12,'FontWeight','bold');
ax13.XAxis.LineWidth = 1.2;
ax13.YAxis.LineWidth = 1.2;
ax13.YAxis.FontSize = 12;
ax13.XAxis.FontSize = 12;

%% S2. Save figure into the output folder
if savefigbool == 1

    saveas(f1,fullfile(output_folder,'f1_drydown_reg.png'));
    
end

end