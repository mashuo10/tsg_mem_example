function tenseg_video_ori_membrane_color(n_t,C,index_b,index_s,S,S_tc,Ca,axislim,fig_handle,highlight_nodes,view_vec, PlotTitle, R3Ddata,lb_ele_t,lb_plate_t,lb_nod_t,num,time,name,savevideo)
% /* This Source Code Form is subject to the terms of the Mozilla Public
% * License, v. 2.0. If a copy of the MPL was not distributed with this
% * file, You can obtain one at http://mozilla.org/MPL/2.0/.
%
% This function make video for dynamic simulation.
%
% Inputs:
%   n_t: time history of tensegrity configuration
%   axislim: limit of axis, like [-20,20,-15,15,0,70], or use []
%   num: number of pictures in the video
%   name: name of the file
%   savevideo: save video or not
%   C_h: hinge connectivity matrix
%   C_rh: rigid hinge connectivity matrix
%   Ca: connectivity matrix of triangle elements
% Outputs:
%	make the video
%%
% automatic axislim
if isempty(axislim)
    %     axislim=='auto'
    nx_t=n_t(1:3:end); min_x=min(min(nx_t));max_x=max(max(nx_t));d_x=max_x-min_x+5e-2;
    ny_t=n_t(2:3:end); min_y=min(min(ny_t));max_y=max(max(ny_t));d_y=max_y-min_y+5e-2;
    nz_t=n_t(3:3:end); min_z=min(min(nz_t));max_z=max(max(nz_t));d_z=max_z-min_z+5e-1;
    
    d=max(max(n_t))-min(min(n_t));
    axislim=[min_x-0.2*d_x,max_x+0.2*d_x,min_y-0.2*d_y,max_y+0.2*d_y,min_z-0.2*d_z,max_z+0.2*d_z];
end
% if nargin ==7 % no radius
%     R3Ddata=[];
% end

if savevideo==1
    hf=figure; hold on
    %     set(gcf,'Position',get(0,'ScreenSize')); % full screen

    for p = 1:floor(size(n_t,2)/num):size(n_t,2)
        N = reshape(n_t(:,p),3,[]);
        %         tenseg_plot(N,C_b,C_s,99,[],[],[],R3Ddata);hold on
        %         delete_index = [7,13];
        %         [N,C_b,C_s] = tenseg_delete_extra_nodes(delete_index,N,C_b,C_s);
%         tenseg_plot(N,C_b,C_s,99,[],[],[],R3Ddata);hold on
        if isempty(lb_ele_t)
            lb_ele=[];
        else
        lb_ele=lb_ele_t(:,p);
        end
        if isempty(lb_nod_t)
            lb_nod=[];
        else
        lb_nod=lb_nod_t(:,p);
        end
        lb_plate=lb_plate_t(:,p);

%         tenseg_plot_CTS_membrane_color_1(N,C_b,C_s,C_l,C_h,C_rh,hf,[],[],[],[],Ca);
        tenseg_plot_CTS_membrane_color_1(N,C,index_b,index_s,S,S_tc,Ca,99,highlight_nodes,view_vec, PlotTitle, R3Ddata,lb_ele,lb_plate,lb_nod,[min([lb_ele_t;lb_plate_t]),max([lb_ele_t;lb_plate_t])]);
        view(30,15);
        set(gcf,'color','w');
        axis(axislim)
           axis off
        tenseg_savegif_forever(name,time/num);
        clf;        
%         hold off;
    end
    close
end
end
