function [SorRa_N2vib,SorRa_N2elc,SorRa_Nelc,SorRa_N2pelc,SorRa_Npelc,SorRa_e,radiance,QR]=...
        Source_radiance( ...
                    N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...% N2 radiance
                    N_BB,Np_BB, ...% N Np radiance
                    N2p_FN_BB,N2p_SN_BB,N2p_Me_BB,...% N2p radiance
                    E_vib_N2,E_elc_N2,E_elc_N,E_elc_N2p,E_elc_Np,E_e,...% energy level
                    Ttr,Tv,Te,...
                    numSp,num_N2vib,num_N2elc,num_Nelc,num_N2pelc,num_Npelc,num_e,...% molar density
                    par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp)% partition function

    %%%%%%%% convert to number density %%%%%%%%%%%%%%%
    NA=6.02214076e23;
    molwSp=[0.0280134; 0.0140067; 0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    massSp=molwSp./NA;
    kb= 1.380649e-23; % J/K
    c=299792458; % m/s

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Bound-bound transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N2
    [Sor_N2vib_BB,Sor_N2_BB,Radi_N2_BB,QR_N2_BB] = BB_N2(N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...
                                            Ttr,Tv,Te,E_vib_N2,num_N2vib,...
                                            E_elc_N2,num_N2elc,...
                                            numSp,massSp,'N2');

    %%%%%%%%%%%%%%%%%%% N
    [Sor_N_BB,Radi_N_BB,QR_N_BB]    = BB_Cal_atom(N_BB,Ttr,Te,E_elc_N,num_Nelc,numSp,massSp,'N');

    %%%%%%%%%%%%%%%%%%% N2p
    [~,Sor_N2p_BB,Radi_N2p_BB,QR_N2p_BB] = BB_N2p(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
                                            Ttr,Tv,Te, E_elc_N2p,num_N2pelc,...
                                            numSp,massSp,'N2p');

    %%%%%%%%%%%%%%%%%%% Np
    [Sor_Np_BB,Radi_Np_BB,QR_Np_BB] = BB_Cal_atom(Np_BB,Ttr,Te,E_elc_Np,num_Npelc,numSp,massSp,'Np');

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-bound transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N2
%     [~,Sor_N2_FB,Radi_N2_FB] = FB_N2(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         Ttr,Tv,Tee, elc_lad_N2p,num_N2pelc,massSp(3));  
      
    %%%%%%%%%%%%%%%%%% Np-N
%     [~,Sor_N_FB,Radi_N_FB] = FB_N(Ttr,Tv,Te, ...
%                                     E_elc_N,num_Nelc, ...
%                                     E_elc_Np,num_Npelc,...
%                                     numSp,massSp);

%     %%%%%%%%%%%%%%%%%%% N2p
%     [~,Sor_N2p_FB,Radi_N2p_FB] = FB_N2p(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         Ttr,Tv,Te, E_elc_N2p,num_N2pelc,massSp(3));
% 
%     %%%%%%%%%%%%%%%%%%% Np
%     [~,Sor_Np_FB,Radi_Np_FB] = FB_Np(N2p_FN_BB,N2p_SN_BB,N2p_Me_BB, ...
%         Ttr,Tv,Te, E_elc_N2p,num_N2pelc,massSp(3));

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%% Free-Free transitions %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%% N



    %%%%%%%%%%%%%%%%%%% Np





    SorRa_N2vib = Sor_N2vib_BB;
    SorRa_N2elc = Sor_N2_BB;
    SorRa_Nelc  = Sor_N_BB;
    SorRa_N2pelc= Sor_N2p_BB;
    SorRa_Npelc = Sor_Np_BB;
    SorRa_e     = 0;

    radiance    = 0;% [Radi_N2_BB'; Radi_N_BB'; Radi_N2p_BB'; Radi_Np_BB';];
    
    QR          = QR_N2_BB + QR_N_BB + QR_N2p_BB + QR_Np_BB;
end




