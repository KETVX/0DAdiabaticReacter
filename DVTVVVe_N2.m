function [Sor_DVTVeVV_N2, Sor_N, WAe_N2_DVe] = DVTVVVe_N2(Ttr,Tv,Te, ...
                            N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ... % database
                            E_vib_N2, par_vib_N2, Num_N2vib, h0Sp, ...% reactants
                            E_elc_N,  par_elc_N,  Num_Nelc,  NumSp)                   % products

    NA=6.02214076e23;
    cmntoJ=1.986e-23; % 1 cm-1
    kb= 1.380649e-23; % J/K
    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% VT N2(X,v) + N2 → N + N +N2 %%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 2022 Fangman cm3/s
    N2_N2_VT_DR=N2_N2_VT_DR.*1e-6; % cm3/s convert to m3/(s)
    row=floor(Ttr/100);
    N2_N2_DVT=N2_N2_VT_DR(:,:,row)+(N2_N2_VT_DR(:,:,row+1)-N2_N2_VT_DR(:,:,row)).*(Ttr/100-row);
    Sor_N2_N2=zeros(length(E_vib_N2),1);
    Sor_N=zeros(length(E_elc_N),1);
    rows=length(E_vib_N2)+1;

    for i=1: length(E_vib_N2)
        react  =[par_vib_N2    E_vib_N2(i,1) 1];
        product=[par_elc_N(1)  E_elc_N(1,1) 2];
        kback=N2_N2_DVT(i,rows)/Keq_DB(Ttr,react,product);  

%         kback=N2_N2_DVT(rows,i)*1e6; % something wrong in the backward rate? 1e6?
        Sor_N2_N2(i)=Sor_N2_N2(i)+(kback*Num_Nelc(1)*Num_Nelc(1)-N2_N2_DVT(i,rows)*Num_N2vib(i))*NumSp(1);
    end

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% VT N2(X,v) + N → N + N + N %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 2022 Fangman cm3/s
    N2_N_VT_DR=N2_N_VT_DR.*1e-6; % cm3/s convert to m3/(s)
    N2_N_DVT=N2_N_VT_DR(:,:,row)+(N2_N_VT_DR(:,:,row+1)-N2_N_VT_DR(:,:,row))*(Ttr/100-row);
    Sor_N2_N=zeros(length(E_vib_N2),1);
    for i=1: length(E_vib_N2)
        react  =[par_vib_N2    E_vib_N2(i,1) 1];
        product=[par_elc_N(1)  E_elc_N(1,1) 2];
        kback=N2_N_DVT(i,rows)/Keq_DB(Ttr,react,product);  
%         kback=0;
%         kback2=N2_N_DVT(rows,i)*1e6;
        Sor_N2_N(i)=Sor_N2_N(i)+(kback*Num_Nelc(1)*Num_Nelc(1)-N2_N_DVT(i,rows)*Num_N2vib(i))*NumSp(2);
    end

    %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% VT N2(X,v) + e → N + N + e %%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   

    Sor_N2_e=zeros(length(E_vib_N2),1);
    row=floor(Te/100);
    N2_e_DVe=N2_e_Ve_DVe(:,:,row)+(N2_e_Ve_DVe(:,:,row+1)-N2_e_Ve_DVe(:,:,row)).*(Te/100-row);
%     Teprows=121; JL0=59; JL50=51; JL100=39; JL150=24;
    for i=1: length(E_vib_N2)

        kf=N2_e_DVe(i,rows);

        react  =[par_vib_N2    E_vib_N2(i,1) 1];
        product=[par_elc_N(1)  E_elc_N(1,1)  2];
        kback=kf/Keq_DB(Ttr,react,product);  

        Sor_N2_e(i)=Sor_N2_e(i)+(kback*Num_Nelc(1)*Num_Nelc(1)-kf*Num_N2vib(i))*NumSp(5);
    end


    Sor_DVTVeVV_N2= [Sor_N2_N2  Sor_N2_N  Sor_N2_e];
    Sor_N(1)=-2*sum(Sor_N2_N2)-2*sum(Sor_N2_N)-2*sum(Sor_N2_e); % formation of N(4S)
    
    WAe_N2_DVe=-sum(Sor_N2_e)*(2*E_elc_N(1)) + sum(Sor_N2_e.*(E_vib_N2(:,1)));

end




