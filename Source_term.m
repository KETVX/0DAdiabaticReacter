function [Source]=Source_term( ...
                 den,N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe,N_e_EIE, ...% vib database 
                 N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...% N2 radiance
                 N_BB,Np_BB, ...% N Np radiance
                 N2p_FN_BB,N2p_SN_BB,N2p_Me_BB,...% N2p radiance
                 Ttr,Tv,Te,U,Moms,...% temperatures
                 y,...% molar density
                 vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,list,i) % energy level

    NA=6.02214076e23;

    if y(length(y)-2)~=0
        a=11;
    end
    if i>1
        [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,Ttr,Tv,Te,~,~]=...
                get_gas(y,U,Ttr,Tv,Te,...
                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,...
                        list,Moms);
        
        MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc); sum(Mol_e)];
    else
        y=y./U;
        Mol_N2vib = y(1:list(1));
        Mol_N2elc = y(list(1)+1:list(2));
        Mol_Nelc  = y(list(2)+1:list(3));
        Mol_N2pelc= y(list(3)+1:list(4));
        Mol_Npelc = y(list(4)+1:list(5));
        Mol_e     = y(length(y)-2);
        MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e)];
    end

    numSp=MolSp.*NA;
    num_N2vib=Mol_N2vib.*NA;
    num_N2elc=Mol_N2elc.*NA;
    num_Nelc=Mol_Nelc.*NA;
    num_N2pelc=Mol_N2pelc.*NA;
    num_Npelc=Mol_Npelc.*NA;
    num_e=Mol_e.*NA;

    vib_lad_N2(:,1)=vib_lad_N2(:,1)./NA; % convert J/mol to J/particle
    elc_lad_N2(:,1)=elc_lad_N2(:,1)./NA; 
    elc_lad_N2(:,5)=elc_lad_N2(:,5)./NA; 
    elc_lad_N(:,1)=elc_lad_N(:,1)./NA; 
    elc_lad_N2p(:,1)=elc_lad_N2p(:,1)./NA; 
    elc_lad_N2p(:,5)=elc_lad_N2p(:,5)./NA; 
    elc_lad_Np(:,1)=elc_lad_Np(:,1)./NA; 

    [par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp,...
        E_vib_N2,E_elc_N2,E_elc_N,E_elc_N2p,E_elc_Np,E_e]=...
        partition(Ttr,Tv,Te,vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);
    %%
    %%%%%%%%%%%%%%%%%%%%%% Collisional processes %%%%%%%%%%%%%%%%%%%%%%
    [SorCo_N2vib,SorCo_N2elc,SorCo_Nelc,SorCo_N2pelc,SorCo_Npelc,SorCo_e,WAe]=...
        Source_collision( ...
                        N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe,N_e_EIE,...(D)VT (D)VE and EIE database
                        Ttr,Tv,Te,U,i,...
                        E_vib_N2,E_elc_N2,E_elc_N,E_elc_N2p,E_elc_Np,E_e,...% energy of every species
                        numSp,num_N2vib,num_N2elc,num_Nelc,num_N2pelc,num_Npelc,num_e,...% molar density
                        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);% partition function

    %%
    %%%%%%%%%%%%%%%%%%%%%% Radiative processes %%%%%%%%%%%%%%%%%%%%%%
    SorRa_N2vib=0; SorRa_N2elc=0; SorRa_Nelc=0; SorRa_N2pelc=0; SorRa_Npelc=0; SorRa_e=0; QR=0;
    [SorRa_N2vib,SorRa_N2elc,SorRa_Nelc,SorRa_N2pelc,SorRa_Npelc,SorRa_e,radiance,QR]=...
        Source_radiance( ...
                        N2_FP_BB,N2_SP_BB,N2_VK_BB,N2_WB_BB,N2_IR_BB,N2_LBH_BB, ...% N2 radiance
                        N_BB,Np_BB, ...% N Np radiance
                        N2p_FN_BB,N2p_SN_BB,N2p_Me_BB,...% N2p radiance
                        E_vib_N2,E_elc_N2,E_elc_N,E_elc_N2p,E_elc_Np,E_e,...% energy level
                        Ttr,Tv,Te,...
                        numSp,num_N2vib,num_N2elc,num_Nelc,num_N2pelc,num_Npelc,num_e,...% molar density
                        par_vib_N2,par_elc_N2,par_elc_N,par_elc_N2p,par_elc_Np,par_e,par_Sp);% partition function

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%% Summation %%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    Sor_N2vib  = (SorCo_N2vib  + SorRa_N2vib)/NA;
    Sor_N2elc  = (SorCo_N2elc  + SorRa_N2elc)/NA;
    Sor_Nelc   = (SorCo_Nelc   + SorRa_Nelc)/NA;
    Sor_N2pelc = (SorCo_N2pelc + SorRa_N2pelc)/NA;
    Sor_Npelc  = (SorCo_Npelc  + SorRa_Npelc)/NA;
    Sor_e      = (SorCo_e      + SorRa_e)/NA;
    
    source_hEc =  WAe - QR;
    source_eEc = -WAe;

    if Sor_e ~=0
        a=11;
    end

    Source=[Sor_N2vib; Sor_N2elc; Sor_Nelc; Sor_N2pelc; Sor_Npelc; Sor_e; source_hEc; source_eEc;];

end



