close all;
clc; clear;

molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.00054858e-3]; %kg/mol
NA=6.02214076e23; kb= 1.380649e-23; % J/K
Runi=NA*kb; % J/mol/K
RSp=Runi./molwSp;

% tlist=linspace(t_min,t_max,n);
mode=[2 1];
if mode(1)==1 % constant volume heat bath 
    n=500;
    t_min=1e-15; 
    t_max=1e-1;
    tlist=logspace(log10(t_min),log10(t_max),n);
    foldername='Heatbath';

elseif mode(1)==2 % Adiabatic reactor 
    n=500;
    t_min=1e-15; 
    t_max=1e-3;
    tlist=logspace(log10(t_min),log10(t_max),n);
    foldername='AdiaReactor';

elseif mode(1)==3
    n1=200;
    t_min1=5e-9; 
    t_max1=1e-3;
    tlist1=logspace(log10(t_min1),log10(t_max1),n1);

    n2=500;
    t_min2=1e-14; 
    t_max2=1e-2;
    tlist2=tlist1(length(tlist1))+logspace(log10(t_min2),log10(t_max2),n2);
    tlist=[tlist1 tlist2];
    foldername='DoubleHeatbath';
    n=n1+n2;
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%RRR read data %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%% spectoscopy data %%%%%%%%%%%%%%%%%%%%%%%%%%%%
nSp=5;
%     h = 6.62607e-34; % J/Hz
%     c = 2.99792458e10; %cm/s
cmntoJ=1.986e-23; % 1 cm-1
eVtoJ=1.60217662e-19; % 1 eV
eVtocmn=eVtoJ/cmntoJ; % 1 eV

Sp_list=zeros(nSp,1);
% N2 vibrational levels
vib_lad = importdata('Energy_ladders/N2＆O2＆NO_vib_ladders.dat');
vib_lad_N2= zeros(length(vib_lad),2);
vib_lad_N2(:,1)=vib_lad(:,2).*eVtoJ.*NA; % unit conversion to J/mol
vib_lad_N2(:,1)=vib_lad_N2(:,1)-vib_lad_N2(1,1);
vib_lad_N2(:,2)=1;
nlel_vib_N2=length(vib_lad_N2);
Sp_list(1)=size(vib_lad_N2,1);

% N2 electronic levels
elc_lad_N2 = importdata('Energy_ladders/N2_elc_ladders.dat');
elc_lad_N2(:,1)=elc_lad_N2(:,1).*cmntoJ.*NA; % convert cm-1 to J/mol
elc_lad_N2(:,5)=elc_lad_N2(:,5).*cmntoJ.*NA; % convert cm-1 to J/mol
% elc_lad_N2 = importdata('Energy_ladders/N2_elc_ladders_Annaloro.dat');
% elc_lad_N2(:,1)=elc_lad_N2(:,1).*eVtoJ.*NA; % convert cm-1 to J/mol
% elc_lad_N2(:,5)=elc_lad_N2(:,5).*eVtoJ.*NA; % convert cm-1 to J/mol
% elc_lad_N2(:,9:size(elc_lad_N2,2))=elc_lad_N2(:,9:size(elc_lad_N2,2)).*eVtocmn; % convert eV to cm-1
nlel_elc_N2=size(elc_lad_N2,1); 
Sp_list(2)=Sp_list(1)+size(elc_lad_N2,1);

% N electronic levels
elc_lad_N = importdata('Energy_ladders/N_elc_ladders.dat');
elc_lad_N(:,1)=elc_lad_N(:,1).*cmntoJ.*NA; % convert cm-1 to J/mol
nlel_elc_N=length(elc_lad_N);
Sp_list(3)=Sp_list(2)+size(elc_lad_N,1);

% N2+ electronic levels
% elc_lad_N2p = importdata('Energy_ladders/N2+_elc_ladders_Aiken.dat');
% elc_lad_N2p(:,1)=elc_lad_N2p(:,1).*cmntoJ.*NA; % convert cm-1 to J/mol
% elc_lad_N2p(:,5)=elc_lad_N2p(:,5).*cmntoJ.*NA; % convert cm-1 to J/mol
elc_lad_N2p = importdata('Energy_ladders/N2+_elc_ladders_Annaloro.dat');
elc_lad_N2p(:,1)=elc_lad_N2p(:,1).*eVtoJ.*NA; % convert eV to J/mol
elc_lad_N2p(:,5)=elc_lad_N2p(:,5).*eVtoJ.*NA; % convert eV to J/mol
elc_lad_N2p(:,9:size(elc_lad_N2p,2))=elc_lad_N2p(:,9:size(elc_lad_N2p,2)).*eVtocmn; % convert eV to cm-1
nlel_elc_N2p=size(elc_lad_N2p,1);
Sp_list(4)=Sp_list(3)+size(elc_lad_N2p,1);

% N+ electronic levels
elc_lad_Np= importdata('Energy_ladders/N+_elc_ladders.dat');
elc_lad_Np(:,1)=elc_lad_Np(:,1).*cmntoJ.*NA; % convert cm-1 to J/mol
nlel_elc_Np=length(elc_lad_Np);
Sp_list(5)=Sp_list(4)+size(elc_lad_Np,1);


%%%%%%%%%%%%%%%%%% (D)VV, (D)VD, (D)Ve, EIE data %%%%%%%%%%%%%%%%%%%
load('Database/N2_N2_VT_DR');
load('Database/N2_N_VT_DR.mat');
load('Database/N_e_EIE.mat');
load('Database/N2_e_Ve_DVe.mat');

%%%%%%%%%%%%%%%%%% Bound-bound transition %%%%%%%%%%%%%%%%%%%
N_BB=load('Radiative transitions/N_BB.dat');
Np_BB=load('Radiative transitions/Np_BB.dat');

N2_FP_BB=readmatrix('Radiative transitions/N2_First-positive_Einstein coefficients.csv');
N2_SP_BB=readmatrix('Radiative transitions/N2_Second-positive_Einstein coefficients.csv');
N2_VK_BB=readmatrix('Radiative transitions/N2_Vegard-Kaplan_Einstein coefficients.csv');
N2_WB_BB=readmatrix('Radiative transitions/N2_Wu-Benesch_Einstein coefficients.csv');
N2_IR_BB=readmatrix('Radiative transitions/N2_IR afterglow_Einstein coefficients.csv');
N2_LBH_BB=readmatrix('Radiative transitions/N2_Lyman-Birge-Hopfield_Einstein coefficients.csv');

N2p_FN_BB=readmatrix('Radiative transitions/N2+_First-negative_Einstein coefficients.csv');
N2p_SN_BB=readmatrix('Radiative transitions/N2+_Second-negative_Einstein coefficients.csv');
N2p_Me_BB=readmatrix('Radiative transitions/N2+_Meinel_Einstein coefficients.csv');

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%% Allocate parameters %%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Denh = zeros(n+1,1,'double');   %total density
Dene = zeros(n+1,1,'double');   %total density
DenSp= zeros(nSp,n+1,'double'); % density
Ttr  = zeros(n+1,1,'double');
Tv_avg  = zeros(n+1,1,'double');
Tv_lsl  = zeros(n+1,1,'double');
Te   = zeros(n+1,1,'double');
P    = zeros(n+1,1,'double');
Ph   = zeros(n+1,1,'double'); 
Pe   = zeros(n+1,1,'double');
H    = zeros(n+1,1,'double');
M    = zeros(n+1,1,'double');
E0   = zeros(n+1,1,'double');
Etrh = zeros(n+1,1,'double'); 
Eve  = zeros(n+1,1,'double');
Hh  = zeros(n+1,1,'double');
He  = zeros(n+1,1,'double');
T_elc_lsl = zeros(n+1,4,'double');
T_elc_avg = zeros(n+1,4,'double');
T_N2exclev = zeros(n+1, size(elc_lad_N2,1), 'double');
T_N2pexclev= zeros(n+1, size(elc_lad_N2p,1), 'double');

% pseudospecies density
D_N2vib = zeros(nlel_vib_N2,n+1,'double'); 
D_N2elc = zeros(nlel_elc_N2,n+1,'double');
D_Nelc  = zeros(nlel_elc_N,n+1,'double');
D_N2pelc= zeros(nlel_elc_N2p,n+1,'double');
D_Npelc = zeros(nlel_elc_Np,n+1,'double');
D_e     = zeros(n+1,1,'double');

% pseudospecies massfraction
MasfSp    = zeros(nSp,n+1,'double');  % mass fraction
Maf_N2vib = zeros(nlel_vib_N2,n+1,'double'); 
Maf_N2elc = zeros(nlel_elc_N2,n+1,'double');
Maf_Nelc  = zeros(nlel_elc_N,n+1,'double');
Maf_N2pelc= zeros(nlel_elc_N2p,n+1,'double');
Maf_Npelc = zeros(nlel_elc_Np,n+1,'double');
Maf_e     = zeros(n+1,1,'double');

% pseudospecies molefraction
MolfSp    = zeros(nSp,n+1,'double');  % mole fraction
Mof_N2vib = zeros(nlel_vib_N2,n+1,'double'); 
Mof_N2elc = zeros(nlel_elc_N2,n+1,'double');
Mof_Nelc  = zeros(nlel_elc_N,n+1,'double');
Mof_N2pelc= zeros(nlel_elc_N2p,n+1,'double');
Mof_Npelc = zeros(nlel_elc_Np,n+1,'double');
Mof_e     = zeros(n+1,1,'double');

% pseudospecies molar density
MolSp     = zeros(nSp,n+1,'double');  % molar fraction
Mol_N2vib = zeros(nlel_vib_N2,n+1,'double'); 
Mol_N2elc = zeros(nlel_elc_N2,n+1,'double');
Mol_Nelc  = zeros(nlel_elc_N,n+1,'double');
Mol_N2pelc= zeros(nlel_elc_N2p,n+1,'double');
Mol_Npelc = zeros(nlel_elc_Np,n+1,'double');
Mol_e     = zeros(n+1,1,'double');

% pseudospecies number density
NumSp     = zeros(nSp,n+1,'double');  % molar fraction
Num_N2vib = zeros(nlel_vib_N2,n+1,'double'); 
Num_N2elc = zeros(nlel_elc_N2,n+1,'double');
Num_Nelc  = zeros(nlel_elc_N,n+1,'double');
Num_N2pelc= zeros(nlel_elc_N2p,n+1,'double');
Num_Npelc = zeros(nlel_elc_Np,n+1,'double');
Num_e     = zeros(n+1,1,'double');



%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%% initial condition %%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%% Excitation %%%%%%%%%%%%%%%%%%%%%%%%%%%
%{
Ttr(:)= 7250;  
Tv_avg(1) = 300;
Te(1) = 300;
Den(1) = 0.2;
MasfSp(1,1)=1;
unitmass_moltotal=sum(MasfSp(:,1)./molwSp);
MolfSp(:,1)= MasfSp(:,1)./molwSp/unitmass_moltotal;
mean_molw  = sum(molwSp.*MolfSp(:,1));
MolSp(:,1) = Den(1).*MasfSp(:,1)./molwSp;
%}

%%%%%%%%%%%%%%%%%% De-excitation%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%{
% Ttr(:) = 3000;  % initail trans temperature
% Tv_avg(1)= 6000;% initail vib temperature
% Te(1)= 6000;    % initail vib temperature
% P(1) = 3.8e5;     % 0.001% electron molar fraction rho=0.2kg/m3

% Ttr(:) = 3450;  % initail trans temperature
% Tv_avg(1)= 6900;% initail vib temperature
% Te(1)= 6900;    % initail vib temperature
% P(1) = 5e5;     % 0.01% electron molar fraction rho=0.2kg/m3

% Ttr(:) = 4150;  % initail trans temperature
% Tv_avg(1)= 8200;% initail vib temperature
% Te(1)= 8200;    % initail vib temperature
% P(1) = 7.5e5;   % 0.1% electron molar fraction rho=0.2kg/m3

Ttr(:) = 5250;   % initail trans tessmperature 
Tv_avg(1)= 10500;% initail vib temperature
Te(1)= 10500;    % initail vib temperature 
P(1) = 12e5;     % Reference pressure (Pa) for the Cantera equilibrium calculation.

% Ttr(:) = 7250;   % initail trans temperature 
% Tv_avg(1)= 14500;% initail vib temperature
% Te(1)=14500;
% P(1) = 20e5;  % 1.1% electron molar fraction rho=0.2kg/m3

composition = 'N2:1';
gasmodel = 'airNASA9ions.yaml'; 
gas1 = Solution(gasmodel);
set(gas1, 'Temperature', Te(1), 'Pressure', P(1), 'MoleFractions', composition); 
equilibrate(gas1,'TP');
gas1
% MasfSp(:,1)=[
%             0 
%             massFraction(gas1,'N')
%             massFraction(gas1,'N2+')
%             massFraction(gas1,'N+') 
%             massFraction(gas1,'e-')];
% Den(1)=density(gas1);
% MasfSp(1,1)=1-sum(MasfSp(:,1));
% unitmass_moltotal=sum(MasfSp(:,1)./molwSp);
% MolfSp(:,1)= MasfSp(:,1)./molwSp/unitmass_moltotal;
% mean_molw  = sum(molwSp.*MolfSp(:,1));
% MolSp(:,1) = Den(1).*MasfSp(:,1)./molwSp;

MolfSp(:,1)=[
            0 
            moleFraction(gas1,'N')
            moleFraction(gas1,'N2+')
            moleFraction(gas1,'N+')
            moleFraction(gas1,'e-')];
MolfSp(1,1)=1-sum(MolfSp(:,1));
moltotal=molarDensity(gas1);
MolSp(:,1)=moltotal.*MolfSp(:,1).*1e3;
DenSp(:,1)=MolSp(:,1).*molwSp;
Den(1)=sum(DenSp(:,1));
%}

%%%%%%%%%%%%%%%% excitation + de-excitation %%%%%%%%%%%%%%%%%%%%%%%%%
if mode(1)==3
    % Excitation
    Ttr(1:n1+1)= 6000;
    Den(1)    = 0.2;
    Tv_avg(1) = 300;
    Te(1)     = 300;
    MasfSp(1,1)=1;
    
    % De-Excitation
    Ttr(n1+2:n+1)= 3000;
    
    unitmass_moltotal=sum(MasfSp(:,1)./molwSp);
    MolfSp(:,1)= MasfSp(:,1)./molwSp/unitmass_moltotal;
    mean_molw  = sum(molwSp.*MolfSp(:,1));
    MolSp(:,1) = Den(1).*MasfSp(:,1)./molwSp;
end
%%%%%%%%%%%%% Boltzmann distribution for initial condition%%%%%%%%%%%%%
% molefraction
% N2 electronic
% Bolt_frac=Boltzmann_allocation(Te(1),elc_lad_N2);
% Mof_N2elc(:,1)=MolfSp(1,1).*Bolt_frac;
% % N2 vibration
% Bolt_frac=Boltzmann_allocation(Tv(1),vib_lad_N2);
% Mof_N2vib(:,1)=Mof_N2elc(1,1)*Bolt_frac;
% % N electronic
% Bolt_frac=Boltzmann_allocation(Te(1),elc_lad_N);
% Mof_Nelc(:,1)=MolfSp(2,1).*Bolt_frac;
% % N2+ electronic
% Bolt_frac=Boltzmann_allocation(Te(1),elc_lad_N2p);
% Mof_N2pelc(:,1)=MolfSp(3,1).*Bolt_frac;
% % N+ electronic
% Bolt_frac=Boltzmann_allocation(Te(1),elc_lad_Np);
% Mof_Npelc(:,1)=MolfSp(4,1).*Bolt_frac;
% % electron
% Mof_e=MolfSp(5,1);

% N2 electronic
Bolt_frac=Boltzmann_allocation2(Ttr(1),Tv_avg(1),Te(1),vib_lad_N2,elc_lad_N2,'N2_electronic');
Mof_N2elc(:,1)=MolfSp(1,1).*Bolt_frac;
% N2 vibration
% Bolt_frac=Boltzmann_allocation2(Ttr(1),Tv(1),Te(1),vib_lad_N2,elc_lad_N2,'N2_vibrational');
Bolt_frac=Boltzmann_allocation(Tv_avg(1),vib_lad_N2);
Mof_N2vib(:,1)=Mof_N2elc(1,1)*Bolt_frac;
% N electronic
Bolt_frac=Boltzmann_allocation2(Ttr(1),Tv_avg(1),Te(1),vib_lad_N2,elc_lad_N,'A_electronic');
Mof_Nelc(:,1)=MolfSp(2,1).*Bolt_frac;
% N2+ electronic
Bolt_frac=Boltzmann_allocation2(Ttr(1),Tv_avg(1),Te(1),vib_lad_N2,elc_lad_N2p,'N2_pelectronic');
Mof_N2pelc(:,1)=MolfSp(3,1).*Bolt_frac;
% N+ electronic
Bolt_frac=Boltzmann_allocation2(Ttr(1),Tv_avg(1),Te(1),vib_lad_N2,elc_lad_Np,'A_electronic');
Mof_Npelc(:,1)=MolfSp(4,1).*Bolt_frac;
% electron
Mof_e=MolfSp(5,1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
Mol_total=sum(MolSp(:,1));
% mole, mole/m3
Mol_N2vib(:,1) = Mof_N2vib(:,1).*Mol_total;
Mol_N2elc(:,1) = Mof_N2elc(:,1).*Mol_total;
Mol_Nelc(:,1)  = Mof_Nelc(:,1).*Mol_total;
Mol_N2pelc(:,1)= Mof_N2pelc(:,1).*Mol_total;
Mol_Npelc(:,1) = Mof_Npelc(:,1).*Mol_total;
Mol_e(1)     = Mof_e(:,1).*Mol_total;

% number density,  1/m3

NumSp(:,1)     = MolSp(:,1).*NA;
Num_N2elc(:,1) = Mol_N2elc(:,1).*NA;
Num_N2vib(:,1) = Mol_N2vib(:,1).*NA;
Num_Nelc(:,1)  = Mol_Nelc(:,1).*NA;
Num_N2pelc(:,1)= Mol_N2pelc(:,1).*NA;
Num_Npelc(:,1) = Mol_Npelc(:,1).*NA;
Num_e(:,1)     = Mol_e(1).*NA;

%%% initial valve
DenSp(:,1)= MolSp(:,1).*molwSp;
Denh(1)   = sum(DenSp(1:nSp-1));


Ph(1)     = kb*Ttr(1)*sum(NumSp(1:nSp-1,1));
Etrh(1)   = calc_Etrh(DenSp(:,1),Ttr(1));

Eve(1)    = calc_Eve(Te(1),Mol_N2vib(:,1),Mol_N2elc(:,1),Mol_Nelc(:,1),Mol_N2pelc(:,1),Mol_Npelc(:,1),...
                     vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np); % J/m3
Dene(1)   = DenSp(nSp);
Hh(1)    = calc_Hh0(DenSp(:,1),Ttr(1),Te(1),0,...
                        Mol_N2vib(:,1),Mol_N2elc(:,1),Mol_Nelc(:,1),Mol_N2pelc(:,1),Mol_Npelc(:,1),...
                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);

He(1)    =  3/2*Num_e(1)*kb*Te(1) + Num_e(1)*kb*Te(1);
Pe(1)     = NumSp(nSp,1)*kb*Te(1);
P(1)      = Ph(1) + Pe(1); 

T_elc_lsl(1,:)=Te(1);
if MolfSp(5,1)>0
    [Tv_lsl(1), T_elc_lsl(1,:), T_N2exclev(1,:), T_N2pexclev(1,:)]=get_Temp_lsl(Ttr(1),T_elc_lsl(1,:),Te(1),vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
                    Mol_N2vib(:,1),Mol_N2elc(:,1),Mol_Nelc(:,1),Mol_N2pelc(:,1),Mol_Npelc(:,1));
end

T_elc_avg(1,:)=Te(1);
Tv_avg(1)=get_Tvib(Mol_N2vib(:,1),vib_lad_N2(:,1),Tv_avg(1));
% [Tv_avg(1), T_elc_avg(1,:)]=get_Temp_avg(Ttr(1),T_elc_avg(1,:),Te(1),vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
%                 Mol_N2vib(:,1),Mol_N2elc(:,1),Mol_Nelc(:,1),Mol_N2pelc(:,1),Mol_Npelc(:,1));
%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%% Isothermal heat bath %%%%%%%%%%%%%%%%%%%

format='Position: %d, Ttr=%10.4f, Tv=%10.4f, Tee=%10.4f, Mol_N2=%10.4e, Mol_N=%6.4f \n';
fprintf(format,1,Ttr(1),Tv_avg(1),Te(1),Mol_N2elc(1,1),Mol_Nelc(1,1));


tlist=[0, tlist]; xlist=tlist;
list=tlist;

for i=2:n+1

    Tspan= [0 tlist(i)-tlist(i-1)];
    y0=[Mol_N2vib(:,i-1); Mol_N2elc(:,i-1); Mol_Nelc(:,i-1);Mol_N2pelc(:,i-1);...
        Mol_Npelc(:,i-1);Mol_e(i-1);Hh(i-1);He(i-1)]; y=y0;

%-----------------------Matlab Ode solver ---------------------------------%

    options=odeset('AbsTol', 1e-40, 'RelTol', 1e-20,'Stats', 'on',  'BDF', 'on', 'OutputSel', 47); %'OutputFcn', @odeplot,
    if MolfSp(1,i-1)>0.99
%     if i<1
        [T,Y]= ode113(@(t,y) ...%     [T,Y]= ode45(@(t,y) ...
                Source_term_HB( ...
                     N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe,N_e_EIE, ...% vib database 
                     N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...% N2 radiance
                     N_BB,Np_BB, ...% N Np radiance
                     N2p_FN_BB,N2p_SN_BB,N2p_Me_BB,...% N2p radiance
                     Ttr(i-1),Tv_avg(i-1),Te(i-1),T_elc_lsl(i-1,:), ...% temperatures
                     y,...% molar density
                     vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,Sp_list,i,mode,Sp_list),... % energy level
                     Tspan,y0);
    else
        [T,Y]= ode15s(@(t,y) ...%     [T,Y]= ode45(@(t,y) ...
                Source_term_HB( ...
                     N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe,N_e_EIE, ...% vib database 
                     N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...% N2 radiance
                     N_BB,Np_BB, ...% N Np radiance
                     N2p_FN_BB,N2p_SN_BB,N2p_Me_BB,...% N2p radiance
                     Ttr(i-1),Tv_avg(i-1),Te(i-1),T_elc_lsl(i-1,:), ...% temperatures
                     y,...% molar density
                     vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,Sp_list,i,mode,Sp_list),... % energy level
                     Tspan,y0);
    end

%----------------------- gas properties----------------------%
%     Source=Source_term_HBSource( ...
%                  N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe,N_e_EIE, ...% vib database 
%                  N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...% N2 radiance
%                  N_BB,Np_BB, ...% N Np radiance
%                  N2p_FN_BB,N2p_SN_BB,N2p_Me_BB,...% N2p radiance
%                  Ttr(i-1),Tv_avg(i-1),Te(i-1),T_elc(i-1,:),0, ...
%                  y,...% molar density
%                  vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,Sp_list,i,mode,Sp_list); % energy level

    Mol_N2vib(:,i) = Y(size(Y,1),1:Sp_list(1));
    Mol_N2elc(:,i) = Y(size(Y,1),Sp_list(1)+1:Sp_list(2));
    Mol_Nelc(:,i)  = Y(size(Y,1),Sp_list(2)+1:Sp_list(3));
    Mol_N2pelc(:,i)= Y(size(Y,1),Sp_list(3)+1:Sp_list(4));
    Mol_Npelc(:,i) = Y(size(Y,1),Sp_list(4)+1:Sp_list(5));
    Mol_e(i)       = Y(size(Y,1),size(Y,2)-2);
    
    Mol_N2elc(1,i)=sum(Mol_N2vib(:,i));
    MolSp(:,i)=[sum(Mol_N2elc(:,i)); sum(Mol_Nelc(:,i)); sum(Mol_N2pelc(:,i)); sum(Mol_Npelc(:,i));Mol_e(i);];
    Mol_total=sum(MolSp(:,i));

    MolfSp(:,i)    = MolSp(:,i)./Mol_total;
    Mof_N2vib(:,i) = Mol_N2vib(:,i)./Mol_total;
    Mof_N2elc(:,i) = Mol_N2elc(:,i)./Mol_total;
    Mof_Nelc(:,i)  = Mol_Nelc(:,i)./Mol_total;
    Mof_N2pelc(:,i)= Mol_N2pelc(:,i)./Mol_total;
    Mof_Npelc(:,i) = Mol_Npelc(:,i)./Mol_total;

    NumSp(:,i)     = MolSp(:,i).*NA;
    Num_N2vib(:,i) = Mol_N2vib(:,i).*NA;
    Num_N2elc(:,i) = Mol_N2elc(:,i).*NA;
    Num_Nelc(:,i)  = Mol_Nelc(:,i).*NA;
    Num_N2pelc(:,i)= Mol_N2pelc(:,i).*NA;
    Num_Npelc(:,i) = Mol_Npelc(:,i).*NA;

    if mode(1)==1 || mode(1)==3
        He(i)  = Y(size(Y,1),length(y));
        if He(i)~=0 && Mol_e(i)~=0
            Te(i)  = He(i)/(3/2*Mol_e(i)*NA*kb + Mol_e(i)*NA*kb);
        else
            Te(i)=Te(1);
        end
        Tv_avg(i)  = get_Tvib(Mol_N2vib(:,i).*NA,vib_lad_N2(:,1),Tv_avg(i-1));

    elseif mode(1)==2
        [Ttr(i),Tv_avg(i),Te(i),Hh(i),He(i),k]=...
        get_gas_AdiRet(Y(size(Y,1),:)',Ttr(i-1),Tv_avg(i-1),Te(i-1),...% gas properties 
                vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,...% energy levels
                Sp_list);
    end

%     [Tv_lsl(i), T_elc(i,:), T_N2exclev(i,:), T_N2pexclev(i,:)]=get_Temp(Ttr(i-1),T_elc(i-1,:),Te(i-1),vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
%                 Mol_N2vib(:,i),Mol_N2elc(:,i),Mol_Nelc(:,i),Mol_N2pelc(:,i),Mol_Npelc(:,i));

    Ph(i)   = sum(MolSp(1:nSp-1,i))*NA*kb*Ttr(i);
    Pe(i)  = Mol_e(i)*NA*kb*Te(i);
    P(i)=Ph(i)+Pe(i);

    format=['Position: %d, \n' ...  
            't=%10.4e,\n' ...
            'P=%10.4e,\n' ...
            'Ttr=%10.4f, \n' ...
            'Te=%10.4f, \n' ...
            'Tv_N2X=%10.4f, \n' ...
            'Molf_N2=%10.4e, Molf_N=%6.4e, Molf_N2+=%6.4e, Molf_N+=%6.4e, Molf_e=%6.4e \n'];
    fprintf('--------------------------------------\n');
    fprintf(format,i,tlist(i),P(i),Ttr(i),Te(i),Tv_avg(i),MolfSp(:,i));

    if i==24
        aa=1;
    end
    if MolfSp(5,i)>0
        [Tv_lsl(i), T_elc_lsl(i,:), T_N2exclev(i,:), T_N2pexclev(i,:)]=get_Temp_lsl(Ttr(i-1),T_elc_lsl(i-1,:),Te(i-1),vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
            Mol_N2vib(:,i),Mol_N2elc(:,i),Mol_Nelc(:,i),Mol_N2pelc(:,i),Mol_Npelc(:,i));
    end

end

% for i=2:n+1
%     if MolfSp(5,i)>0
%         [Tv_lsl(i), T_elc_lsl(i,:), T_N2exclev(i,:), T_N2pexclev(i,:)]=get_Temp_lsl(Ttr(i-1),T_elc_lsl(i-1,:),Te(i-1),vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
%             Mol_N2vib(:,i),Mol_N2elc(:,i),Mol_Nelc(:,i),Mol_N2pelc(:,i),Mol_Npelc(:,i));
%     end
% end
% N2_Vibspec=[xlist; Ttr'; Tv']';
% save('Data/N2_Vibspec_Tv_5154ND.dat','N2_Vibspec','-ascii');

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%% Post processing %%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Postpro(DenSp,Num_N2vib(:,i),Num_Nelc(:,i),U,P,xlist);
%                 1     2   3    4    5    6     
Relaxation_N2CR=[tlist; P'; Pe'; Ttr'; Te'; ...
%               7-61       62-67     68-113     115-                   124
              Mol_N2vib; Mol_N2elc; Mol_Nelc; Mol_N2pelc; Mol_Npelc; Mol_e']';

save('Data/N2CR_HB.dat','Relaxation_N2CR','-ascii');
save('Data/N2CR_HB.mat','Relaxation_N2CR');

Data.t=tlist;
Data.P=P;
Data.Pe=Pe;
Data.Ttr=Ttr;
Data.Tv_avg=Tv_avg;
Data.Tv_lsl=Tv_lsl;
Data.Te=Te;
Data.T_N2exclev=T_N2exclev;
Data.T_N2pexclev=T_N2pexclev;
Data.T_elc=T_elc_lsl;

Data.MolSp=MolSp;
Data.Mol_N2vib=Mol_N2vib;
Data.Mol_N2elc=Mol_N2elc;
Data.Mol_Nelc=Mol_Nelc;
Data.Mol_N2pelc=Mol_N2pelc;
Data.Mol_Npelc=Mol_Npelc;
Data.Mol_e=Mol_e;

Data.MolfSp=MolfSp;
Data.Mof_N2vib=Mof_N2vib;
Data.Mof_N2elc=Mof_N2elc;
Data.Mof_Nelc=Mof_Nelc;
Data.Mof_N2pelc=Mof_N2pelc;
Data.Mof_Npelc=Mof_Npelc;
Data.Mof_e=Mof_e;

Data.NumSp=NumSp;
Data.Num_N2elc=Num_N2elc;
Data.Num_N2vib=Num_N2vib;
Data.Num_Nelc=Num_Nelc;
Data.Num_N2pelc=Num_N2pelc;
Data.Num_Npelc=Num_Npelc;
Data.Num_e=Num_e;

save(['Data_HB&AR/' foldername '/N2CR_HB.mat'],'Data');
