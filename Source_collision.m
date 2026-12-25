function [Sor_N2vib,Sor_N2elc,Sor_Nelc,Sor_N2pelc,Sor_Npelc,Sor_e,WAe]=...
                Source_collision( ...
                        N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe,N_e_EIE,...vibrational database
                        Ttr,Tv,Te,U,i,...
                        E_vib_N2,E_elc_N2,E_elc_N,E_elc_N2p,E_elc_Np,E_e,...% energy of every species
                        NumSp,Num_N2vib,Num_N2elc,Num_Nelc,Num_N2pelc,Num_Npelc,Num_e,...% molar density
                        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp)% partition function

%     [Mol_N2vib,Mol_Nelc,Ttr,Tv,Tee,~,~]=get_gas(y,U,Ttr,vib_lad_N2,Moms,UH0);

    NA=6.02214076e23;
    h0Sp=[0; 472680; 1509508; 1882128;  0]./NA; % T=298K, P=1atm, convert J/mol to J/particle ,
    molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    massSp=molwSp./NA;

%     spmd (3)
%     if labindex==1
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%% Vibrational excitation process %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%% Molecule N2 
    [Sor_N2vib_VTVe,WAe_N2_Ve] = VTVVVe_N2(Ttr,Tv,Te, ...
        N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ...
        E_vib_N2,par_vib_N2,Num_N2vib,NumSp);
    Sor_N2vib_VTVe=sum(Sor_N2vib_VTVe,2);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%% Electronic excitation process  %%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%% Molecule N2  
    Sor_N2vib_EE=0; Sor_N2_EE=zeros(size(E_elc_N2,1),1); WAe_N2_EE=0;
    [Sor_N2vib_EE,Sor_N2_EE,WAe_N2_EE] = EE_N2(Ttr,Tv,Te, ...
        E_vib_N2,E_elc_N2,Num_N2elc,Num_N2vib,NumSp,massSp,h0Sp(1),...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);
    Sor_N2vib_EE=sum(Sor_N2vib_EE,2);
    Sor_N2_EE=sum(Sor_N2_EE,2);

    %%%%%%%%%%%%%%% Atom N
    Sor_N_EE=0; WAe_N_EE=0;
    if i>1
    [Sor_N_EE,WAe_N_EE] = EE_N(Ttr,Tv,Te,N_e_EIE, ...
        E_elc_N,Num_Nelc,NumSp,massSp,h0Sp(2), ...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);
    Sor_N_EE=sum(Sor_N_EE,2);
    end

%     Sor_N2p_EE=zeros(size(E_elc_N2p,1),1); WAe_N2p_EE=0;
%     Sor_Np_EE=zeros(size(E_elc_Np,1),1); WAe_Np_EE=0;
    if i>1
        %%%%%%%%%%%%%% Molecular ion N2p
        Sor_N2p_EE=zeros(size(E_elc_N2p,1),1); WAe_N2p_EE=0;
        [Sor_N2p_EE,WAe_N2p_EE] = EE_N2p(Ttr,Tv,Te, ...
            E_elc_N2p,Num_N2pelc,NumSp,massSp,h0Sp(3), ...
            par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);
        Sor_N2p_EE=sum(Sor_N2p_EE,2);
    end   

    %%%%%%%%%%%%%% Atomic ion Np
%     Sor_Np_EE=zeros(size(E_elc_Np,1),1); WAe_Np_EE=0;
    [Sor_Np_EE,WAe_Np_EE] = EE_Np(Ttr,Tv,Te, ...
        E_elc_Np,Num_Npelc,NumSp,massSp,h0Sp(4), ...
        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);
%     Sor_Np_EE=sum(Sor_Np_EE);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%% Dissociation process %%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % N2 dissociation (ground state)
    [Sor_N2vib_DVTVe, Sor_N_DVTVe, WAe_N2_DVe] = DVTVVVe_N2(Ttr,Tv,Te, ...
                            N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ... % database
                            E_vib_N2,par_vib_N2,Num_N2vib,h0Sp, ...% reactants
                            E_elc_N, par_elc_N, Num_Nelc, NumSp);         % products
    % Sum collision partners by column and keep one value per energy level.
    Sor_N2vib_DVTVe=sum(Sor_N2vib_DVTVe,2);

    % N2 dissociation (excited states) 
    Sor_N2_Di=0; Sor_N_Di1=0; WAe_N2_Di=0;
    [Sor_N2_Di, Sor_N_Di1, WAe_N2_Di] = Di_N2(Ttr,Tv,Te, ...
                            E_elc_N2,par_elc_N2,Num_N2elc, ... % reactants
                            E_elc_N, par_elc_N, Num_Nelc, ...% products
                            NumSp,h0Sp,i);
    Sor_N2_Di=sum(Sor_N2_Di,2);
    Sor_N_Di1=sum(Sor_N_Di1,2);

    Sor_N2p_Di=0; Sor_N_Di2=0; Sor_Np_Di=0; WAe_N2p_Di=0;
    if i>1
    % N2p dissociation 
    [Sor_N2p_Di, Sor_N_Di2, Sor_Np_Di, WAe_N2p_Di] = Di_N2p(Ttr,Tv,Te, ...
                            E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% reactants
                            E_elc_N,  par_elc_N,  Num_Nelc,...     % products
                            E_elc_Np, par_elc_Np, Num_Npelc,...  % products
                            NumSp,h0Sp); 
    Sor_N2p_Di=sum(Sor_N2p_Di,2);
    Sor_N_Di2 =sum(Sor_N_Di2,2);
    end
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%% Ionization process %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_Ion=0; Sor_N2_Ion=0; Sor_N2p_Ion=0; Sor_e_N2Ion=0; WAe_N2_Ion=0;
    Sor_N_Ion=0; Sor_Np_Ion=0; Sor_e_NIon=0; WAe_N_Ion=0;

    % N2
    if i>1
    [Sor_N2vib_Ion, Sor_N2_Ion, Sor_N2p_Ion, Sor_e_N2Ion, WAe_N2_Ion] = Ion_N2(Ttr,Tv,Te, ...
                                           E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                           E_elc_N2,par_elc_N2,Num_N2elc,...
                                           E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                           par_e,NumSp,h0Sp,massSp,U);  
%     % N xxx
    [Sor_N_Ion, Sor_Np_Ion, Sor_e_NIon, WAe_N_Ion] = Ion_N(Ttr,Tv,Te, ... 
                                       E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                       E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                       par_e,NumSp,h0Sp,massSp,U);
%     Sor_N_Ion=sum(Sor_N_Ion);
%     Sor_Np_Ion=sum(Sor_Np_Ion);

    end
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%% Excitation transfer %%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_ET=0; Sor_N2_ET=0; Sor_N_ET=0; Sor_N2p_ET=0; Sor_Np_ET=0; Sor_e_ET=0;
    [Sor_N2vib_ET, Sor_N2_ET, Sor_N_ET, Sor_N2p_ET, Sor_Np_ET, Sor_e_ET] = ET_Sp( ...
                                   Ttr,Tv,Te, ... 
                                   E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                   E_elc_N2,par_elc_N2,Num_N2elc,...
                                   E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                   E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                   E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                   par_e,NumSp); 

    
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%% Dissociative recombination %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %xxx
    Sor_N2vib_DR=0; Sor_N2_DR=0; Sor_N_DR=0; Sor_N2p_DR=0; Sor_Np_DR=0; Sor_e_DR=0; WAe_DR=0;
    if i>1
        [Sor_N2vib_DR, Sor_N2_DR, Sor_N_DR, Sor_N2p_DR, Sor_Np_DR, Sor_e_DR, WAe_DR] = DR_Sp( ...
                                       Ttr,Tv,Te, ... 
                                       E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                       E_elc_N2,par_elc_N2,Num_N2elc,...
                                       E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                       E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                       E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                       par_e,NumSp,massSp,U); 
    end
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%% Charge exchange %%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib_CE=0; Sor_N2_CE=0; Sor_N_CE=0; Sor_N2p_CE=0; Sor_Np_CE=0; Sor_e_CE=0;
    [Sor_N2vib_CE, Sor_N2_CE, Sor_N_CE, Sor_N2p_CE, Sor_Np_CE, Sor_e_CE] = CE_Sp( ...
                                   Ttr,Tv,Te, ... 
                                   E_vib_N2,par_vib_N2,Num_N2vib, ...% reactants
                                   E_elc_N2,par_elc_N2,Num_N2elc,...
                                   E_elc_N,par_elc_N,Num_Nelc,...% reactants
                                   E_elc_N2p,par_elc_N2p,Num_N2pelc, ...% products
                                   E_elc_Np,par_elc_Np,Num_Npelc, ...% products
                                   par_e,NumSp); 

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%% Elastic collision %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    WAe_ela = Elastic_collision(Ttr,Te,massSp,NumSp);

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%% Summation %%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib = Sor_N2vib_VTVe + Sor_N2vib_DVTVe + Sor_N2vib_EE +...
                Sor_N2vib_Ion  + Sor_N2vib_ET    + Sor_N2vib_DR +...
                Sor_N2vib_CE;

    Sor_N2elc = Sor_N2_EE + Sor_N2_Di + Sor_N2_Ion +...
                Sor_N2_ET + Sor_N2_DR + Sor_N2_CE;

    Sor_Nelc =  Sor_N_EE  + Sor_N_DVTVe + Sor_N_Di1 + Sor_N_Di2 +...
                Sor_N_Ion + Sor_N_ET    + Sor_N_DR  + Sor_N_CE;

    Sor_N2pelc= Sor_N2p_EE+ Sor_N2p_Di + Sor_N2p_Ion + Sor_N2p_ET+ Sor_N2p_DR +...
                Sor_N2p_CE;

    Sor_Npelc = Sor_Np_EE + Sor_Np_Di + Sor_Np_Ion + Sor_Np_ET +...
                Sor_Np_DR + Sor_Np_CE;

    Sor_e = Sor_e_N2Ion + Sor_e_NIon +Sor_e_ET +Sor_e_DR + Sor_e_CE;

    WAe_Inela = WAe_N2_Ve  + WAe_N2_EE + WAe_N_EE   + WAe_N2p_EE + WAe_Np_EE +...
                WAe_N2_DVe + WAe_N2_Di + WAe_N2p_Di + WAe_N2_Ion + WAe_N_Ion +...
                WAe_DR;

    WAe = WAe_ela + WAe_Inela;
    if WAe~=0 || Sor_e~=0 ||abs(WAe)>1e-10
        a=11;
    end
    if isnan(WAe)==1 || Sor_e<0
        aa=11;
    end
    if abs(WAe)>1e10
        aa=11;
    end
end









