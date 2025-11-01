function tenseg_plot_result(out_tspan,data,legend1,label,name,saveimg,linepro)
% /* This Source Code Form is subject to the terms of the Mozilla Public
% * License, v. 2.0. If a copy of the MPL was not distributed with this
% * file, You can obtain one at http://mozilla.org/MPL/2.0/.
%
% This function plot the result of dynamic analysis.
%
% Inputs:
%   data: data to be ploted, can be coordinate, velocity, force, each row
%   is a term changing with time
%	legend: lengend(1),(2)...
%   lable:[xlabel,ylabel];
% Outputs:
%%	plot the results
figure
for i=1:size(data,1)
%      n='rb';
%      plot(out_tspan,data(i,:),n(1,i),'linewidth',1);hold on
       plot(out_tspan,data(i,:),linepro{i},'linewidth',2);hold on
end
% plot(out_tspan,data,'linewidth',2);
set(gca,"FontName",'Times New Roman','fontsize',16,'linewidth',1.15);
legend(legend1,'location','best','fontsize',16);
% ylabel(label(2),'fontsize',18);
% xlabel(label(1),'fontsize',18);


% % % 截取图形的一部分
% xlim([0.3, 0.4]);
% ylim([25, 30]);

ylabel(label(2),'Interpreter','latex');
xlabel(label(1),'Interpreter','latex');
set(gca,'fontsize', 18,'linewidth',1.15)   %改
set(gca,'ticklength',1.2*get(gca,'ticklength'))

if saveimg==1
    saveas(gcf,name);
end

% grid on;
grid off;
fig=gcf;
% fig.Position(3:4)=[400,200];   %change fig size
fig.Position(3:4)=[800,350];   %change fig size
end

