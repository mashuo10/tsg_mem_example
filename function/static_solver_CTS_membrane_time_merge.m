function data_out=static_solver_CTS_membrane_time_merge(data)
%solve nonlinear equilibrium equations using modified Newton method
%converge to stable equilibrium, considering substep, for CTS( including
%TTS)

global E Ia Ib C S w ne Xb Xa dXa l_l_int l_tc_int C_t C_l  S_tc B_epsilon C_pl_bar A_p t_p  l0_l D
% minimize total energy? (1: use, 0: not use) it's time consuming
use_energy=0;

%% input data
C=data.C;
C_l=data.C_l;
C_t=data.C_t;
C_pl_bar=data.C_pl_bar;

np=data.np;
C_pn_i=data.C_pn_i;
U_t=data.U_t;
R=data.R;
% N=data.N;
ne=data.ne;
Ia=data.Ia;
Ib=data.Ib;
S=data.S;
S_tc=data.S_tc;
D=data.D;
% index_l=data.index_l;
% index_t=data.index_t;
B_epsilon=data.B_epsilon;
B_epsilon_2=data.B_epsilon_2;
substep=data.substep;
E_p=data.E_p;
A_p=data.A_p;
t_p=data.t_p;
E_t=data.E_t;
A_t=data.A_t;

E_1=data.E_1;
A_1=data.A_1;
% consti_data=data.consti_data;
% material=data.material;
l0_tc_t=data.l0_tc_t;            
l0_l_t=data.l0_l_t;   
% w0=data.w;
if  isfield(data,'w_t')
    if size(data.w_t,2)==substep
        w_t=data.w_t;
    elseif size(data.w_t,2)==1
        w_t=data.w_t*linspace(0,1,substep);
    end
else
    w_t=linspace(0,0,substep);
end

% dXb=data.dXb;
if  isfield(data,'dnb_t')
    if size(data.dnb_t,2)==substep
        dXb_t=data.dnb_t;
    elseif size(data.dnb_t,2)==1
        dXb_t=data.dnb_t*linspace(0,1,substep);
    end
else
    dXb_t=linspace(0,0,substep);
end
% l0_0=data.l0;
% if size(data.l0_t,2)==substep
%     l0_t=data.l0_t;
% elseif size(data.l0_t,2)==1
%     l0_t=data.l0_t*linspace(1,1,substep);
% end

if  isfield(data,'subsubstep')
    subsubstep=data.subsubstep;
else
    subsubstep=30;          %default ssubstep
end

X0=data.N(:);
data_out=data;     %initialize output data
data_out.E_out=E_p*ones(1,substep);


%% calculate equilibrium
X_a=X0;               %initialize configuration
X_b=X0;               %initialize configuration
Xb0=Ib'*X_a;           %pinned node
Xb0=Ib'*X_b;           %pinned node

% E=E_p;
% lamda=linspace(0,1,substep);    %coefficient for substep
num_slack=ne*zeros(substep+1,1);    %num of string slack
Xa=Ia'*X_a;
Xa=Ia'*X_b;
% cont=2;
%  u=1e-1;

 
% E_tc=pinv(S_tc')*E_t;   % Young's modulus of truss
% A_tc=pinv(S_tc')*A_t;    % area of truss
for k=1:substep
    w=w_t(:,k);               %external force
    Xb1=Xb0+dXb_t(:,k);         %创新方法改变节点n
    Xb=Xb0+dXb_t(:,k);          %传统方法改变u，所以这里Xb不变
%     l0_tc=l0_tc_t(:,k);         %forced enlongation of string
    l0_l=l0_l_t(:,k);         %forced enlongation of string
    U=U_t(:,k);

    disp(k);
    E1_end=[];  

    tic;
    X_a0=[Ia';Ib']\[Xa;Xb];
    X_a=X_a0+U;
    

    for i=1:np

    X_pn_i{i}=kron(cell2mat(C_pn_i(i)),eye(3))*X_a0; 

    X_local_i{i}=kron(eye(3),R')*X_pn_i{i};
    
    xi=X_local_i{i}(1,:);
    yi=X_local_i{i}(2,:);
    xj=X_local_i{i}(4,:);
    yj=X_local_i{i}(5,:);
    xk=X_local_i{i}(7,:);
    yk=X_local_i{i}(8,:);

    delta=0.5*(xj*yk-xk*yj-xi*yk+xk*yi+xi*yj-xj*yi);

    U_pn_i{i}=kron(cell2mat(C_pn_i(i)),eye(3))*U; 

    U_local_i{i}=kron(eye(3),R')*U_pn_i{i};    %局部坐标下的位移


    P1=[yj-yk;yk-yi;yi-yj];
    P2=[xk-xj;xi-xk;xj-xi];
    P3=[0;0;0];   

    X1=U_local_i{i}(1:3:end,:);
    X2=U_local_i{i}(2:3:end,:);
    X3=U_local_i{i}(3:3:end,:);
    
    H=1/(2*delta)*[P1'*X1,P2'*X1,0;P1'*X2,P2'*X2,0;P1'*X3,P2'*X3,0];
    

    E=0.5*(H+H'+H'*H);

    E1=[E(1,1),E(2,2),E(1,2)]';

    E1_end=[E1_end;E1];

    end
    toc
    time_a=sum(toc);

    T1=D*E1_end;


        T1_x=T1(1:3:end,:);
        T1_y=T1(2:3:end,:);
        T1_xy=T1(3:3:end,:);
        
        T1_mises=sqrt(diag(T1_x*T1_x')+diag(T1_y*T1_y')-diag(T1_x*T1_y')+3*diag(T1_xy*T1_xy'));  %mises应力
%% FDM
        X_b=[Ia';Ib']\[Xa;Xb1];
         
        l_l=sqrt(sum((reshape(X_b,3,[])*C_l').^2))';  % elements' length of panel lines
        Delta_l_l=l_l-l0_l; 
t_l_1=diag(E_1)*diag(A_1)*inv(diag(l0_l))*Delta_l_l;
% t_l_1=kron((diag(E_p)*diag(A_p)),eye(3))*Delta_l_l;
%%
       tic;
        X_b=[Ia';Ib']\[Xa;Xb1];
        l_l=sqrt(sum((reshape(X_b,3,[])*C_l').^2))';  % elements' length of panel lines
        Delta_l_l=l_l-l0_l;   
        epsilon=(B_epsilon)\C_pl_bar*Delta_l_l;

        toc
    %%
    mu=0.3;
    epsilon_x2=epsilon(1:3:end,:);
    epsilon_y2=epsilon(2:3:end,:);
    epsilon_xy2=epsilon(3:3:end,:);
    epsilon_eq=1/(1+mu)*sqrt(((epsilon_x2-epsilon_y2).^ 2+epsilon_y2.^ 2+ epsilon_x2.^ 2+6*((epsilon_xy2).^ 2))/2);
%%
        time_b=sum(toc);

        sigma_l=D*epsilon;

        sigma_x=sigma_l(1:3:end,:);
        sigma_y=sigma_l(2:3:end,:);
         tau_xy=sigma_l(3:3:end,:);
        
        sigma_mises=sqrt(diag(sigma_x*sigma_x')+diag(sigma_y*sigma_y')-diag(sigma_x*sigma_y')+3*diag(tau_xy*tau_xy'));  %mises应力


        difference=abs(T1_mises-sigma_mises)./T1_mises;

    t_l=(inv(B_epsilon)*C_pl_bar)'*D*kron((diag(A_p)*diag(t_p)),eye(3))*inv(B_epsilon)*C_pl_bar*Delta_l_l;

     %% use delta_l^2
    tic;
    X_b1=[Ia';Ib']\[Xa;Xb1];
    l_l1=sqrt(sum((reshape(X_b1,3,[])*C_l').^2))';  % elements' length of panel lines
    Delta_l_l_2=l_l1.^2-l0_l.^2;
    E2=0.5*((B_epsilon_2)\C_pl_bar)*Delta_l_l_2;
    num2=C_pl_bar*Delta_l_l_2;
    toc

    time_c=sum(toc);
    %%
    mu=0.3;
    epsilon_x2=E2(1:3:end,:);
    epsilon_y2=E2(2:3:end,:);
    epsilon_xy2=E2(3:3:end,:);
    num1=reshape(E2,3,[]);
    E2_eq=1/(1+mu)*sqrt(((epsilon_x2-epsilon_y2).^ 2+epsilon_y2.^ 2+ epsilon_x2.^ 2+6*((epsilon_xy2).^ 2))/2);

%%
    sigma_l2=D*E2;

    sigma_x2=sigma_l2(1:3:end,:);
    sigma_y2=sigma_l2(2:3:end,:);
    tau_xy2=sigma_l2(3:3:end,:);
        
    sigma_mises2=sqrt(diag(sigma_x2*sigma_x2')+diag(sigma_y2*sigma_y2')-diag(sigma_x2*sigma_y2')+3*diag(tau_xy2*tau_xy2'));  %mises应力

    %% output data
    %         t=cputime;



    data_out.N_a_out{k}=reshape(X_a,3,[]);
    data_out.N_b_out{k}=reshape(X_b,3,[]);

    data_out.n_a_out(:,k)=X_a;
    data_out.n_b_out(:,k)=X_b;
    data_out.time_a(:,k)=time_a;
    data_out.time_b(:,k)=time_b;
    data_out.time_c(:,k)=time_c;

    data_out.difference(:,k)=difference; %差值
    data_out.sigma_mises_out(:,k)=sigma_mises; 
    data_out.sigma_mises2_out(:,k)=sigma_mises2; 
    data_out.T1_mises_out(:,k)=T1_mises; 
    %     data_out.l_out(:,k)=l;
    %     data_out.q_out(:,k)=q;
    %     data_out.E_out(:,k)=E;
    data_out.E2_eq_out(:,k)=E2_eq; 

     data_out.epsilon_eq_out(:,k)=epsilon_eq; 

    data_out.epsilon_out(:,k)=epsilon; 
    data_out.sigma_l_out(:,k)=sigma_l;     %sigma_l
    data_out.E1_end_out(:,k)=E1_end;
    data_out.E2_out(:,k)=E2;
    data_out.T1_out(:,k)=T1;     %sigma_l 
    data_out.t_l_out(:,k)=t_l;     %sigma_l 
    data_out.t_l_1_out(:,k)=t_l_1;     %sigma_l 


%     data_out.t_tc_out(:,k)=t_tc;      %member force
    % data_out.V{k}=energy_cal(data_out);
%     data_out.Fpn_out(k)=norm(Ia'*Fp);
end
data_out.E=E;
% data_out.N=reshape(X,3,[]);









