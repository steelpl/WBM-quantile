% S7_filledts_plot.m: plot the time series of gap-filled soil moisture, and
%                     display part of them as an example
%
%
%
% SYNTAX [output] = S7_filledts_plot(tt,ts_out,savefigbool,output_folder)
%
%
% inputs: tt: utc time series with a time step of targeted deltaT (n * 1)
%         ts_out: a data matrix of gap-filled soil moisture:
%                 precipitation, soil moisture observation, estimated moisture
%                 loss, gap-filled soil moisture, quality flags (n * 5)
%         savefigbool: a boolean index to save figure or not: save (1)
%         output_folder: the pathway to save the figure
%
%
% output: output: nan;
%
%
%
% Runze Zhang, 08/2024
%
%



function [output] = S7_filledts_plot(tt,ts_out,savefigbool,output_folder)

output = nan;

%% S0. Figure plotting
f2 = figure('Color','w','Position',[54.600000000000000,1.842000000000000e+02,1.427200000000000e+03,4.912000000000001e+02],'Visible','on');

mksz = 5;
wdsz = 1000;

ax = gca;
% find and use row indexes for smap, low-quality, and normal-quality
% filled-in soil moisture
ax.YAxis(1).Color = 'k';
idx_smap = find(ts_out(:,5) == 4);
idx_fill = find(ts_out(:,5) == 0);
idx_lfil = find(ts_out(:,5) == 1 | ts_out(:,5) == 2 | ts_out(:,5) == 3);

plot(tt,ts_out(:,4),'k-');
hold on;
k1 = plot(tt(idx_smap),ts_out(idx_smap,4),'o','MarkerSize',mksz, 'MarkerFaceColor','k','MarkerEdgeColor','b');
k2 = plot(tt(idx_fill),ts_out(idx_fill,4),'o','MarkerSize',mksz, 'MarkerFaceColor','y','MarkerEdgeColor','b');
k3 = plot(tt(idx_lfil),ts_out(idx_lfil,4),'o','MarkerSize',mksz, 'MarkerFaceColor','y','MarkerEdgeColor','r');


random_tt = randi(size(tt,1)-wdsz + 1);
random_tt = [random_tt,random_tt+wdsz-1];

xlim([tt(random_tt(1)),tt(random_tt(2))]);
ylim([0,0.5]);
yticks([0,0.2,0.4,0.5]);
xlabel('UTC time')
ylabel('Soil Moisture (m^3/m^3)');

yyaxis right;
ax.YAxis(2).Color = 'k';
b1 = bar(tt,ts_out(:,1));
b1(1).BarWidth = 1;
b1(1).FaceColor =  'b';
ylim([0, 400]);
yticks([0, 100, 200, 300, 400]);
ylabel('Precipitation (mm/day)');

legend([k1,k2,k3,b1],'SMAP observed soil moisture','Filled-in soil moisture','Low-quality filled-in soil moisutre','GPM precipitation','fontsize',12,'fontweight','bold');

%% S2. Figure Saving
if savefigbool == 1

    saveas(f2,fullfile(output_folder,'f2_sm_filled.png'));
end

end