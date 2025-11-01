
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%A Clustered Cable Net(deployable)%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% /* This Source Code Form is subject to the terms of the Mozilla Public
% * License, v. 2.0. If a copy of the MPL was not distributed with this
% * file, You can obtain one at http://mozilla.org/MPL/2.0/.
%
% [1] structure design(define N, C, boundary constraints, clustering,
% calculate equilibrium matrix,
% group matrix,prestress mode, minimal mass design)
% [2] calculate tangent stiffness matrix, material
% stiffness, geometry stiffness,
% [3] dynamic simulation

%EXAMPLE
clc; clear all; close all;
% Global variable
[consti_data,Eb,Es,sigmab,sigmas,rho_b,rho_s]=material_lib('Steel_Q345','Steel_string');
material{1}='linear_elastic'; % index for material properties: multielastic, plastic.
material{2}=0; % index for considering slack of string (1) for yes,(0) for no (for compare with ANSYS)

% cross section design cofficient
hollow_solid=0;          % use hollow bar or solid bar in minimal mass design (1)hollow (0)solid
c_b=0.1;           % coefficient of safty of bars 0.5
c_s=0.1;           % coefficient of safty of strings 0.3

% static analysis set
substep_1=40;
substep=40;             % substep
lumped=0;               % use lumped matrix 1-yes,0-no
saveimg=0;              % save image or not (1) yes (0)no
savedata=1;             % save data or not (1) yes (0)no
savevideo=1;            % make video(1) or not(0)
gravity=0;              % consider gravity 1 for yes, 0 for no
% move_ground=0;          % for earthquake, use pinned nodes motion(1) or add inertia force in free node(0) 

%dynamic analysis set
dt=1e-4;               % time step in dynamic simulation
auto_dt=0;              % use(1 or 0) auto time step, converengency is guaranteed if used
tf=1;                   % final time of dynamic simulation
out_dt=1e-4;            % output data interval(approximately, not exatly)

amplitude=0;            % amplitude of external force of ground motion 
period=0.5;             %period of seismic

%% N C of the structure
% Manually specify node positions of double layer prism.
alpha=0;beta=0;gamma=0;        %Angles about the z, y, x axes
R=[cos(alpha)*cos(beta),cos(alpha)*sin(beta)*sin(gamma)-sin(alpha)*cos(gamma),cos(alpha)*sin(beta)*cos(gamma)+sin(alpha)*sin(gamma);
   sin(alpha)*cos(beta),sin(alpha)*sin(beta)*sin(gamma)+cos(alpha)*cos(gamma),sin(alpha)*sin(beta)*cos(gamma)-cos(alpha)*sin(gamma);
   -sin(beta),cos(beta)*sin(gamma),cos(beta)*cos(gamma)];   % rotation matrix
P_org=[0;0;0];    %Distance from local coordinates to global coordinates
width=0.1;
r=10; h=30; p=3; f=8;       % radius; height; number of edge; Edge Divisions

beta=180*(0.5-1/p); 	% rotation angle
for i=1:p               % nodal coordinate matrix N
    N_initial(:,i)=3*r*[cos(2*pi*(i-1)/p),sin(2*pi*(i-1)/p),0];
end
for i=p+1:2*p
    N_initial(:,i)=[3*r*cos(2*pi*(i-1)/p+beta*pi/180),3*r*sin(2*pi*(i-1)/p+beta*pi/180),h];
end

a=4;
b=5;    %The three nodes required to form a triangle.
c=6;

N_f=N_initial([1 2 3],[a b c]); %The three nodes required to define a triangle.
N_new=membrane_f2(N_f,f);  %Nodal Coordinates Arranged by Row Post-Division
N=[N_initial,N_new];

%panel lines      
C_l_in=[];
for i=1:(f-1)
    C_l_in_j=zeros(3*i,2); 
    for j=1:i 
        C_l_in_j(1+3*(j-1):(3*j),:)=[3+j+(1+(i-1))*(i-1)/2,3+j+(1+(i-1))*(i-1)/2+i;3+j+(1+(i-1))*(i-1)/2+i,3+j+(1+(i-1))*(i-1)/2+i+1;3+j+(1+(i-1))*(i-1)/2,3+j+(1+(i-1))*(i-1)/2+(i+1)];
    end 
    C_l_in = [C_l_in;C_l_in_j];    
end

C_l_in(C_l_in==4)=a;   
C_l_in(C_l_in==5)=-1;    
C_l_in(C_l_in==(4+(1+(f-1))*(f-1)/2))=b;     
C_l_in(C_l_in==-1)=(4+(1+(f-1))*(f-1)/2);        
C_l_in(C_l_in==6)=-2;   
C_l_in(C_l_in==(3+(1+f)*f/2))=c;            
C_l_in(C_l_in==-2)=(3+(1+f)*f/2);


C_b_in = [1,5;2,6;3,4];  %bar
C_s_in = [1,4;2,5;3,6];  %string
C_t_in = [C_b_in;C_s_in];  % truss

% Convert the above matrices into full connectivity matrices.
C_l = tenseg_ind2C(C_l_in,N);   %connectivity matrices of panel lines\
C_b = tenseg_ind2C(C_b_in,N);   %connectivity matrices of bar
C_s = tenseg_ind2C(C_s_in,N);   %connectivity matrices of string
C_t = tenseg_ind2C(C_t_in,N);   %connectivity matrices of truss

C=[C_b;C_s;C_l];
index_b=[1:size(C_b_in,1)]';
index_s=[size(C_b_in,1)+1:size(C_b_in,1)+size(C_s_in,1)]';
[ne,nn]=size(C);        % ne:No.of element;nn:No.of node
[npl,~]=size(C_l);      % npl:No.of panel lines
[nt,~]=size(C_t);       % nt:No.of truss
% Plot the structure to make sure it looks right
tenseg_plot_membrane(N,C_b,C_s,C_l);

%% connectivity of triangle element Ca
% Ca can be written in a function!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
Ca=[];
for i=1:(f-1)
    Ca_i=zeros(3,1+2*(i-1));
    Ca_i(1,:)=floor(linspace(4+(1+(i-1))*(i-1)/2,4+(1+(i-1))*(i-1)/2+(i-1),1+2*(i-1))); 
    Ca_i(2,:)=ceil(linspace(4+(1+i)*i/2,4+(1+i)*i/2+(i-1),1+2*(i-1)));                  
    Ca_i(3,1:2:end)=Ca_i(2,1:2:end)+1;     
    Ca_i(3,2:2:end)=Ca_i(2,2:2:end)-i;     
    Ca=[Ca,Ca_i];
end

Ca(Ca==4)=a;   
Ca(Ca==5)=-1;   
Ca(Ca==(4+(1+(f-1))*(f-1)/2))=b;     
Ca(Ca==-1)=(4+(1+(f-1))*(f-1)/2);        
Ca(Ca==6)=-2;   
Ca(Ca==(3+(1+f)*f/2))=c;            
Ca(Ca==-2)=(3+(1+f)*f/2);
[~,np]=size(Ca);        % np:No.of plate

% plot the origami configuration
tenseg_plot_ori_membrane(N,C_b,C_s,C_l,[],[],[],[],[30,30],[],[],Ca);
axis off;
%% Boundary constraints
 pinned_X=[1,2,3]'; pinned_Y=[1,2,3]'; pinned_Z=[1,2,3]';
[Ia,Ib,a,b]=tenseg_boundary(pinned_X,pinned_Y,pinned_Z,nn);
%% C_pl_bar
 C_pl=zeros(np,3);  %Cpl
 C_pl=[];
for i=1:(f-1)
    C_pl_i=zeros(1+2*(i-1),3);
    C_pl_i(1,:)=[1+3*(1+(i-1))*(i-1)/2,2+3*(1+(i-1))*(i-1)/2,3+3*(1+(i-1))*(i-1)/2];
    for j=1:(i-1)
    C_pl_i(2*j,1)=C_pl_i(2*j-1,1)-(2+3*(i-2));  
    C_pl_i(2*j,2:3)=C_pl_i(2*j-1,2:3)+1;       
    C_pl_i(2*j+1,1)=C_pl_i(2*j,1)+(2+3*(i-1));  
    C_pl_i(2*j+1,2:3)=C_pl_i(2*j,2:3)+2;        
    end
    C_pl=[C_pl;C_pl_i];
end
 [C_pl_bar,C_pl_bar_i]=tenseg_ind2C_bar(C_pl,C_l,Ca);

%% Connectivity matrix without considering node order
C_pn=Ca';
[ C_pn_bar,n_pn_i, n_pn_i_local,C_pn_i] = tenseg_ind2C_membrane( C_pn,N,R,P_org );

%% Mass matrix of the plate
rho_p=0.1;                  % density of panel
t_p=6e-3*ones(np,1);        % thickness of panel
A_p=tenseg_A_p(Ca,N);       % area of panel
mass_p=rho_p.*A_p.*t_p;     % mass of panel
M_p=1/12*kron((C_pn_bar'*diag(mass_p)*C_pn_bar+diag(diag(C_pn_bar'*diag(mass_p)*C_pn_bar))),eye(3)); % mass matrix of panel

%% Group/Clustered information 
gr=[];     % number of elements in one group
Gp=tenseg_str_gp(gr,C);    %generate group matrix
S=Gp';                      % clustering matrix as group matrix
gr_tc=[];     % number of elements in one group(for truss)
Gp_tc=tenseg_str_gp(gr_tc,C_t);    %generate group matrix(for truss)
S_tc=Gp_tc';                      % clustering matrix as group matrix(for truss)

%% self-stress design
%Calculate equilibrium matrix and member length
[A_2t,A_2ta,A_2tc,A_2tac,A_2l,A_2la,l_t,l_tc,l_l,l,l_c]=tenseg_equilibrium_matrix_truss_lines(N,C,C_t,C_l,S,S_tc,Ia);

for i=1:np
    xi=n_pn_i_local{i}(1,:);
    yi=n_pn_i_local{i}(2,:);
    xj=n_pn_i_local{i}(4,:);   %Local Coordinates
    yj=n_pn_i_local{i}(5,:);
    xk=n_pn_i_local{i}(7,:);
    yk=n_pn_i_local{i}(8,:);

    S1_i=[xj-xi;yj-yi];
    S2_i=[xk-xj;yk-yj];    %Bar Element Vector in Local Coordinates
    S3_i=[xi-xk;yi-yk];

    S1_1=S1_i(1,:);
    S1_2=S1_i(2,:);
    S2_1=S2_i(1,:);
    S2_2=S2_i(2,:);
    S3_1=S3_i(1,:);
    S3_2=S3_i(2,:);

    B_epsilon_2_i{i}=[S1_1^2,S1_2^2,2*S1_1*S1_2;
                      S2_1^2,S2_2^2,2*S2_1*S2_2;
                      S3_1^2,S3_2^2,2*S3_1*S3_2];
end
B_epsilon_2=blkdiag(B_epsilon_2_i{:}); 

E_p=1e8*ones(np,1);     % Young's modulus of panel
mu=0.3;     %Poisson's Ratio                
D1=[(E_p(1)/(1-mu^2)),diag(mu*E_p(1)/(1-mu^2)),0;
    mu*E_p(1)/(1-mu^2),diag(E_p(1)/(1-mu^2)),0;
    0,0,E_p(1)/2*(1+mu)]; 
D=kron(eye(np),D1);

%%
Delta_l_l_2=1*ones(npl,1);
l0_l=sqrt(l_l.^2-Delta_l_l_2);
Delta_l_l=l_l-l0_l;

A_2E=A_2l*0.5*diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3));
pVe_pn=A_2l*0.5*diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*Delta_l_l_2;
t_l=0.5*diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*Delta_l_l_2;
T=(B_epsilon_2\C_pl_bar)*Delta_l_l_2;
A_b=1e-2*ones(size(C_b,1),1);       % area of bar
A_s=1e-4*ones(size(C_s,1),1);    % area of string
A_t=[A_b;A_s];   % area of truss
E_b=2.06e11*ones(size(C_b,1),1);    % Young's modulus of bar
E_s=7.59e10*ones(size(C_s,1),1);    % Young's modulus of string
E_t=[E_b;E_s];
l0_t=[65;65;65;33;33;33];
l0_tc=S_tc*l0_t;
E_tc=pinv(S_tc')*E_t;   % Young's modulus of truss
A_tc=pinv(S_tc')*A_t;    % area of truss
l0=[l0_l;l0_t];
l0_c=S*l0;
Delta_l_tc=l_tc-l0_tc;

pVtc_pn=A_2tc*diag(E_tc)*diag(A_tc)*diag(l0_tc.^-1)*Delta_l_tc;   %partial_Vt/partial_n
t_tc=diag(E_tc)*diag(A_tc)*diag(l0_tc.^-1)*Delta_l_tc;
pV_pn=[A_2tc,A_2l]*[t_tc;t_l];  %  partial_V/partial_n=partial_Vt/partial_n+partial_Vp/partial_n
Ke_p=A_2l*(0.5*diag((B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*Delta_l_l_2)*A_2l'+ ...
           diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*diag(l_l)*A_2l');
Kg_p=kron(C_l'*diag(l_l.^-1)*diag(t_l)*C_l,eye(3))-A_2l*diag(l_l.^-1)*diag(t_l)*A_2l';
Kt_p=Ke_p+Kg_p;   %partial_2Vp/partial_n*partial_n'
Ke_tc=A_2tc*diag(E_tc)*diag(A_tc)*diag(l0_tc.^-1)*A_2tc';
Kg_tc=kron(C_t'*diag(l_t.^-1)*diag(S_tc'*t_tc)*C_t,eye(3))-A_2t*diag(l_t.^-1)*diag(S_tc'*t_tc)*A_2t';
Kt_tc=Ke_tc+Kg_tc;   %partial_2Vt/partial_n*partial_n'

K_t=Kt_p+Kt_tc;   %partial_2V/partial_n*partial_n'

A_2tcl=[A_2tc,A_2l];
A_2tcla=Ia'*A_2tcl;

%SVD of equilibrium matrix
[U1,U2,V1,V2,S1]=tenseg_svd(A_2tcla);

%% Mass matrix of the bar and the string
rho=7870*ones(size(C_t,1),1);
mass=rho.*A_t.*l0_t;
M_b=1/6*kron((abs(C_t)'*diag(mass)*abs(C_t)+diag(diag(abs(C_t)'*diag(mass)*abs(C_t)))),eye(3));
M=M_p+M_b;  %Global Mass Matrix
%% cross sectional design
index_l=(1:1:npl);              % index of bar in compression
index_t=setdiff(1:size(S,1),index_l);	% index of strings

%% tangent stiffness matrix
%  plot the mode shape of tangent stiffness matrix
% 
% Kt_aa=Ia'*K_t*Ia;
% Kt_aa=(Kt_aa+Kt_aa')/2;  % this is to make sure Kt is symmetric
% [K_mode,D1] = eig(Kt_aa);         % eigenvalue of tangent stiffness matrix
% k=diag(D1);  
% [k_sort,I]=sort(k);
% K_mode_sort=K_mode(:,I);
% % plot the mode shape of tgent stiffness matrix
% num_plt=1:3;
% plot_mode_ori_membrane_color(K_mode_sort,k_sort,N,Ia,C,index_b,index_s,C_l,[],[],l,'tangent stiffness matrix',...
%     'Order of Eigenvalue','Eigenvalue of Stiffness (N/m)',num_plt,0.1, saveimg,3,S,S_tc,Ca);

%%  damping matrix
Cd=1e-3*eye(3*nn,3*nn);
%% mode analysis
% [V_mode,D1] = eig(Kt_aa,Ia'*M*Ia);         % calculate vibration mode
% w_2=diag(D1);                                    % eigen value of 
% omega=real(sqrt(w_2))/2/pi;                   % frequency in Hz
% [omega_sort,I]=sort(omega);
% V_mode_sort=V_mode(:,I);
% 
% plot_mode_ori_membrane_color(V_mode_sort,omega_sort,N,Ia,C,index_b,index_s,C_l,[],[],l,'natrual vibration',...
%     'Order of Vibration Mode','Frequency (Hz)',num_plt,0.1 ,saveimg,3,S,S_tc,Ca);

%% external force, forced motion of nodes, shrink of strings
% calculate external force and 
ind_w=[];w=[];   %external force in Z 
ind_dnb=[]; dnb0=[];
ind_dl0_tc=[4,5,6]; dl0_tc=[-15,-15,-15];   %shrink string Length
ind_dl0_l=[];dl0_l=[];
p=1;  %Number of Load Cycles
substep = substep*p;
[w_t,dnb_t,l0_tc_t,l0_l_t,Ia,Ib]=tenseg_load_prestress_membrane(substep,substep_1,ind_w,w,ind_dnb,dnb0,ind_dl0_tc,dl0_tc,ind_dl0_l,dl0_l,l0_tc,l0_l,b,gravity,[0;0;9.8],C,M,p);

%% Step1: statics: equilibrium calculation
% input data
data.N=N; data.C=C; data.C_l=C_l;data.C_t=C_t;data.C_pl_bar=C_pl_bar;
data.ne=ne; data.nn=nn; data.Ia=Ia; data.Ib=Ib;data.S=S;data.S_tc=S_tc;data.D=D;
data.A_p=A_p;data.t_p=t_p;data.E_t=E_t; data.A_t=A_t; data.index_l=index_l; data.index_t=index_t;data.B_epsilon_2=B_epsilon_2;
data.consti_data=consti_data;   data.material=material; %constitue info
data.w_t=w_t;  % external force
data.dnb_t=dnb_t;           % forced movement of pinned nodes
data.l0_tc_t=l0_tc_t;            % forced change of rest length
data.l0_l_t=l0_l_t;            % forced change of rest length
data.substep=substep;    % substep
% nonlinear analysis
tic;
data_out1=static_solver_CTS_membrane_new(data); 
toc
time_b=sum(toc);
n_t=data_out1.n_out;          %nodal coordinate in every step
T=data_out1.T_out;    %sigma_l
sigma_mises=data_out1.sigma_mises_out;  %sigma_mises
t_t=data_out1.t_tc_out;        %t_tc
N_out=data_out1.N_out;


%%  after form-finding 
N=cell2mat(N_out(2));  %Using the statically deformed shape as the initial model for dynamics.
[A_2t,A_2ta,A_2tc,A_2tac,A_2l,A_2la,l_t,l_tc,l_l,l,l_c]=tenseg_equilibrium_matrix_truss_lines(N,C,C_t,C_l,S,S_tc,Ia);

E_p=1e8*ones(np,1);     % Young's modulus of panel
mu=0.3;      %Poisson's Ratio                   
D1=[(E_p(1)/(1-mu^2)),diag(mu*E_p(1)/(1-mu^2)),0;
    mu*E_p(1)/(1-mu^2),diag(E_p(1)/(1-mu^2)),0;
    0,0,E_p(1)/2*(1+mu)]; 
D=kron(eye(np),D1);

Delta_l_l_2=1*ones(npl,1);
l0_l=sqrt(l_l.^2-Delta_l_l_2);
Delta_l_l=l_l-l0_l;
A_2E=A_2l*0.5*diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3));
pVe_pn=A_2l*0.5*diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*Delta_l_l_2;
t_l=0.5*diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*Delta_l_l_2;
E_b=2.06e11*ones(size(C_b,1),1);    % Young's modulus of bar
E_s=7.59e10*ones(size(C_s,1),1);    % Young's modulus of string
E_t=[E_b;E_s];  % Young's modulus of truss
A_b=1e-2*ones(size(C_b,1),1);       % area of bar
A_s=1e-4*ones(size(C_s,1),1);    % area of string
A_t=[A_b;A_s];   % area of truss
l0_t=[65;65;65;33;33;33];
l0_tc=S_tc*l0_t;
E_tc=pinv(S_tc')*E_t;   % Young's modulus of truss
A_tc=pinv(S_tc')*A_t;    % area of truss
l0=[l0_l;l0_t];
l0_c=S*l0;
Delta_l_tc=l_tc-l0_tc;


pVtc_pn=A_2tc*diag(E_tc)*diag(A_tc)*diag(l0_tc.^-1)*Delta_l_tc;   %partial_Vt/partial_n
t_tc=diag(E_tc)*diag(A_tc)*diag(l0_tc.^-1)*Delta_l_tc;
pV_pn=[A_2tc,A_2l]*[t_tc;t_l];  %  partial_V/partial_n=partial_Vt/partial_n+partial_Vp/partial_n
Ke_p=A_2l*(0.5*diag((B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*Delta_l_l_2)*A_2l'+ ...
           diag(l_l)*(B_epsilon_2\C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*(B_epsilon_2\C_pl_bar)*diag(l_l)*A_2l');
Kg_p=kron(C_l'*diag(l_l.^-1)*diag(t_l)*C_l,eye(3))-A_2l*diag(l_l.^-1)*diag(t_l)*A_2l';
Kt_p=Ke_p+Kg_p;   %partial_2Vp/partial_n*partial_n'
Ke_tc=A_2tc*diag(E_tc)*diag(A_tc)*diag(l0_tc.^-1)*A_2tc';
Kg_tc=kron(C_t'*diag(l_t.^-1)*diag(S_tc'*t_tc)*C_t,eye(3))-A_2t*diag(l_t.^-1)*diag(S_tc'*t_tc)*A_2t';
Kt_tc=Ke_tc+Kg_tc;   %partial_2Vt/partial_n*partial_n'
K_t=Kt_p+Kt_tc;   %partial_2V/partial_n*partial_n'

% tangent stiffness matrix 
Kt_aa=Ia'*K_t*Ia;
Kt_aa=(Kt_aa+Kt_aa')/2;  % this is to make sure Kt is symmetric

[K_mode,D1] = eig(Kt_aa);         % eigenvalue of tangent stiffness matrix
k=diag(D1);  
[k_sort,I]=sort(k);
K_mode_sort=K_mode(:,I);
% plot the mode shape of tgent stiffness matrix
num_plt=1:3;
plot_mode_ori_membrane_color(K_mode_sort,k_sort,N,Ia,C,index_b,index_s,C_l,[],[],l,'tangent stiffness matrix',...
    'Order of Eigenvalue','Eigenvalue of Stiffness (N/m)',num_plt,0.1, saveimg,3,S,S_tc,Ca);

% mode analysis
[V_mode,D1] = eig(Kt_aa,Ia'*M*Ia);         % calculate vibration mode
w_2=diag(D1);                                    % eigen value of 
omega=real(sqrt(w_2))/2/pi;                   % frequency in Hz
[omega_sort,I]=sort(omega);
V_mode_sort=V_mode(:,I);
plot_mode_ori_membrane_color(V_mode_sort,omega_sort,N,Ia,C,index_b,index_s,C_l,[],[],l,'natrual vibration',...
    'Order of Vibration Mode','Frequency (Hz)',num_plt,0.1 ,saveimg,3,S,S_tc,Ca);

%% plot sigma_l
tenseg_plot_result(1:substep,T([1,2,3],:),{'\it\sigma_{x,1}','\it\sigma_{y,1}','\it\tau_{xy,1}'},{'Substep','Stress (Pa)'},'plot_member_force.png',saveimg,{'-o','-.v','--x'});
grid off;
%% Plot nodal coordinate curve X Y
tenseg_plot_result(1:substep,n_t([10,11,12,64,65,66],:),{'{\itx}_1','{\ity}_1','{\itz}_1','{\itx}_2','{\ity}_2','{\itz}_2'},{'Substep','Coordinate (m)'},'plot_coordinate.png',saveimg,{'-','-.','--','-o','-.v','--x'});
grid off;

%% plot CTS membrane with color
index_b=find(t_t(:,end)<0);              % index of bar in compression
index_s=find(t_t(:,end)>0);              % index of string in compression

%% Plot configuration
 j=linspace(1e-5,1,10);
for i=1:10
    num=ceil(j(i)*size(n_t,2));
tenseg_plot_CTS_membrane_color_3(reshape(n_t(:,num),3,[]),C,index_b,index_s,S,S_tc,Ca,[],[],[30,30],[],[],t_t,sigma_mises,[],[min([t_t;sigma_mises]),max([t_t;sigma_mises])]);    
 axis off;
end
%% save output data
if savedata==1
    save (['prism','.mat']);
end
%% make video of the dynamic
icrm=size(n_t,2);                               
name=['prism'];
tenseg_video_ori_membrane_color_t_m(n_t,C,index_b,index_s,S,S_tc,Ca,[],[],[],[],[],[],t_t,sigma_mises,[],min(substep,50),tf,name,savevideo)

%% Step 2: dynamics:change rest length of strings
% time step 
if auto_dt
dt=pi/(8*max(omega)); % time step dt is 1/8 of the smallest period, guarantee convergence in solving ODE
end
tspan=0:dt:tf;
tspan1=0:dt:tf/2;
out_tspan=interp1(tspan,tspan,0:out_dt:tf, 'nearest','extrap');  % output data time span

% calculate external force and 
ind_w=[];w=[];
ind_dl0_tc=[4,5,6]; dl0_tc=[-15,-15,-15];
ind_dl0_l=[];dl0_l=[];
N=cell2mat(N_out(1));  

[w_t,l0_tc_t,l0_l_t]=tenseg_load_prestress_CTS_membrane(tspan,ind_w,w,'ramp',ind_dl0_tc,dl0_tc,l0_tc,ind_dl0_l,dl0_l,l0_l,gravity,[0;0;9.8],C,M);
% boundary node motion info
[~,dnb_t,dnb_d_t,dnb_dd_t,dz_a_t]=tenseg_ex_force_membrane(tspan1,a,b,'vib_force',gravity,[0;0;9.8],C,M,[1,2],amplitude,period);
dnb_t=[dnb_t,dnb_t(:,end)*ones(1,numel(tspan)-numel(tspan1))];
dnb_d_t=[dnb_d_t,dnb_d_t(:,end)*ones(1,numel(tspan)-numel(tspan1))];
dnb_dd_t=[dnb_dd_t,dnb_dd_t(:,end)*ones(1,numel(tspan)-numel(tspan1))];
% give initial speed of free coordinates
n0a_d=zeros(numel(a),1);                    %initial speed in X direction
    %% dynamics calculation
% input data
data.N=N; data.C_t=C_t;data.C_l=C_l; data.ne=ne; data.nn=nn;data.np=np; data.Ia=Ia; data.Ib=Ib;data.S_tc=S_tc;
data.E_tc=E_tc; data.A_tc=A_tc; data.A_p=A_p;data.t_p=t_p; data.B_epsilon_2=B_epsilon_2; data.C_pl_bar=C_pl_bar;
data.D=D;  %Transformation Matrix  data.material=material; %constitue info
data.w_t=w_t;           % external force
data.dnb_t=dnb_t; data.dnb_d_t=dnb_d_t;  data.dnb_dd_t=dnb_dd_t; % forced movement of pinned nodes
data.l0_l_t=l0_l_t; data.l0_tc_t=l0_tc_t;         
data.n0a_d=n0a_d;        %initial speed of free coordinates
data.M=M;data.Cd=Cd; %Damping Matrix
data.tf=tf;data.dt=dt;data.tspan=tspan;data.out_tspan=out_tspan;

%% dynamic analysis
% solve dynamic equation
data_out=dynamic_solver_CTS_membrane_new(data);        %solve ODE of dynamic equation
% time history of structure
t_tc_t=data_out.t_tc_t;
T_p_t=data_out.T_p_t;
sigma_mises_t=data_out.sigma_mises_t;
n_t=data_out.n_t;   %time history of nodal coordinate 
nd_t=data_out.nd_t;   %time history of nodal coordinate

%% Plot configuration
 j=linspace(1e-5,1,10);
for i=1:10
    num=ceil(j(i)*size(n_t,2));
tenseg_plot_CTS_membrane_color_3(reshape(n_t(:,num),3,[]),C,index_b,index_s,S,S_tc,Ca,[],[],[30,30],[],[],t_tc_t,sigma_mises_t,[],[min([t_tc_t;sigma_mises_t]),max([t_tc_t;sigma_mises_t])]);    
 axis off;
end
%% make video of the dynamic
icrm=size(n_t,2); 
name=['prism_dynamic'];
tenseg_video_ori_membrane_color_t_m(n_t,C,index_b,index_s,S,S_tc,Ca,[],[],[],[],[],[],t_tc_t,sigma_mises_t,[],min(substep,50),tf,name,savevideo)

%% plot sigma_l
tenseg_plot_result(out_tspan,T_p_t([1,2,3],:),{'\it\sigma_{x,1}','\it\sigma_{y,1}','\it\tau_{xy,1}'},{'Time (s)','Stress (Pa)'},'plot_member_force.png',saveimg,{'-','--','-.'});
grid off;
%% Plot nodal coordinate curve X Y
tenseg_plot_result(out_tspan,n_t([64,65,66],:),{'{\itx}_2','{\ity}_2','{\itz}_2'},{'Time (s)','Coordinate (m)'},'plot_coordinate.png',saveimg,{'-','--','-.'});
grid off;

%% save output data
if savedata==1
    save (['prism_dynamic',num2str(tf),'.mat']);
end