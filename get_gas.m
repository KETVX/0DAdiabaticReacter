function [Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,Mol_e,Ttr,Tv_N2X,Te,Hh0,He0,U,k]=...
            get_gas(y,U,Ttr,Tv,Te,...
                    vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np,...
                    list,Moms)
    kb= 1.380649e-23;
    Ttrold=Ttr;Teold=Te;

    NA=6.02214076e23;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    Mol_N2vib = y(1:list(1))./U;
    Mol_N2elc = y(list(1)+1:list(2))./U;
    Mol_Nelc  = y(list(2)+1:list(3))./U;
    Mol_N2pelc= y(list(3)+1:list(4))./U;
    Mol_Npelc = y(list(4)+1:list(5))./U;
    Mol_e     = y(length(y)-2)./U;
    UHh0=y(length(y)-1);
    UHe0=y(length(y));
    MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e);];
    DenSp=MolSp.*molwSp;
    Tv_N2X= get_Tvib(Mol_N2vib,vib_lad_N2(:,1),Tv(1));

    Ttrold=Ttr;Teold=Te;
    Mol_N2vibold=Mol_N2vib;   Mol_N2elcold=Mol_N2elc; Mol_Nelcold=Mol_Nelc; 
    Mol_N2pelcold=Mol_N2pelc; Mol_Npelcold=Mol_Npelc; Mol_eold=Mol_e;
    Tv_N2Xold=Tv_N2X;

    if UHe0==0 ||  Mol_e==0 
        Te=Tv_N2X;
    end
   % calculation errors at present
    error_MC  = (Moms - calc_Moms(DenSp,Ttr,Te,U));
    error_Ehc = (UHh0 - U*calc_Hh0(DenSp,Ttr,Te,U,...
                                    Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                    vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np));
    error_EeC = (UHe0 - U*calc_He0(DenSp,Mol_e,U,Te));
    
%     if UHe0==0 || Mol_e==0
%         error_EeC_rela=0;
%         Mol_e=0;
%         UHe0=0;
%     end
    errortotal=abs(error_MC/Moms) + abs(error_Ehc/UHh0) + abs(error_EeC/UHe0);
    if UHe0==0 ||  Mol_e==0 
            errortotal=abs(error_MC/Moms) + abs(error_Ehc/UHh0);
    end
    k=0;
    Tv_N2X= get_Tvib(Mol_N2vib,vib_lad_N2(:,1),Tv);

    % Newton interation for gas properties
    while errortotal>1e-10
%     while abs(error_MC/Moms)+abs(error_Ehc/UHh0)>1e-10 || (error_EeC/UHe0)>1e-5
        k=k+1;

        %%%%%%%%%%%%%%%%%%%%% Small variation in U %%%%%%%%%%%%%%%%%%%%%%%%
        Uchange=U+1e-0;
        Up=U+Uchange;
        MC_errorU = Moms - calc_Moms(DenSp,Ttr,Te,Up);
        EhC_errorU = UHh0 - Up*calc_Hh0(DenSp,Ttr,Te,Up,...
                                        Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);
        EeC_errorU = UHe0 - Up*calc_He0(DenSp,Mol_e,Up,Te);
        dMCdU=(MC_errorU-error_MC)/Uchange;
        dEhCdU=(EhC_errorU-error_Ehc)/Uchange;
        dEeCdU=(EeC_errorU-error_EeC)/Uchange;

        % Small variation in Ttr
        Tchange=Ttr+1e-0;
        if Tchange==0
            c=1;
        end
        Ttrp=Ttr+Tchange;
        MC_errorT  = Moms - calc_Moms(DenSp,Ttrp,Te,U);
        EhC_errorT = UHh0 - U*calc_Hh0(DenSp,Ttrp,Te,U,...
                                        Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);
        EeC_errorT = UHe0 - U*calc_He0(DenSp,Mol_e,U,Te);
        
        dMCdT=(MC_errorT-error_MC)/Tchange;
        dEhCdT=(EhC_errorT-error_Ehc)/Tchange;
        dEeCdT=(EeC_errorT-error_EeC)/Tchange;

        % Small variation in Te
        Techange=Te+1e-0;
        Tep=Te+Techange;
        MC_errorTe  = Moms - calc_Moms(DenSp,Ttr,Tep,U);
        EhC_errorTe = UHh0 - U*calc_Hh0(DenSp,Ttr,Tep,U,...
                                        Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);
        EeC_errorTe = UHe0 - U*calc_He0(DenSp,Mol_e,U,Tep);

        dMCdTe=(MC_errorTe-error_MC)/Techange;
        dEhCdTe=(EhC_errorTe-error_Ehc)/Techange;
        dEeCdTe=(EeC_errorTe-error_EeC)/Techange;

        % calculate the change
        A=[dMCdU  dMCdT  dMCdTe;
           dEhCdU dEhCdT dEhCdTe;
           dEeCdU dEeCdT dEeCdTe];
        x=zeros(3,1);

        if Mol_e==0
            A=[dMCdU  dMCdT;
               dEhCdU dEhCdT];
            b=[-error_MC; -error_Ehc];
            x(1:2)=A\b;
%             x(1:2) = linsolve(A, b);
        else
            b=[-error_MC; -error_Ehc; -error_EeC];
%             x=A\b;
%             x = linsolve(A, b);
            x=lsqminnorm(A,b);
%             x=pinv(A)*b;
        end
        
        % Make the change
        MaxChange=0.2;
        if abs(x(1)/U)>MaxChange
            x(1)=MaxChange*U*x(1)/abs(x(1));
        end
        if abs(x(2)/Ttr)>MaxChange
            x(2)=MaxChange*Ttr*x(2)/abs(x(2));
        end       
        if abs(x(3)/Te)>MaxChange
            x(3)=MaxChange*Te*x(3)/abs(x(3));
        end    
        U  =U  + x(1); 
        Ttr=Ttr+ x(2);      
        Te =Te + x(3);

        %%%%%%%%%%%%%%%%%% calculate errors at present %%%%%%%%%%%%%%%%%%
        Mol_N2vib = y(1:list(1))./U;
        Mol_N2elc = y(list(1)+1:list(2))./U;
        Mol_Nelc  = y(list(2)+1:list(3))./U;
        Mol_N2pelc= y(list(3)+1:list(4))./U;
        Mol_Npelc = y(list(4)+1:list(5))./U;
        Mol_e     = y(length(y)-2)./U;
        MolSp=[sum(Mol_N2vib) + sum(Mol_N2elc(2:size(Mol_N2elc,1))); sum(Mol_Nelc); sum(Mol_N2pelc); sum(Mol_Npelc);sum(Mol_e);];
        DenSp=MolSp.*molwSp;

        error_MC  = Moms - calc_Moms(DenSp,Ttr,Te,U);
        error_Ehc = UHh0 - U*calc_Hh0(DenSp,Ttr,Te,U,...
                                        Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc,...
                                        vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np);
        error_EeC = UHe0 - U*calc_He0(DenSp,Mol_e,U,Te);

        errortotal=abs(error_MC/Moms) + abs(error_Ehc/UHh0) + abs(error_EeC/UHe0);
        if UHe0==0 ||  Mol_e==0 
            errortotal=abs(error_MC/Moms) + abs(error_Ehc/UHh0);
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

        if (k>500)
            
            format='Interation too slow in get_gas, k= %d, errortotal=%6.4e \n';
            fprintf(format,k,errortotal);

            if errortotal>1e-5
                Te=(UHe0/U-DenSp(5)*U*U/2)/(3/2*Mol_e*NA*kb + Mol_e*NA*kb);
%                 Ttr=Ttrold; Te=Teold;
%                 Mol_N2vib=Mol_N2vibold;   Mol_N2elc=Mol_N2elcold; Mol_Nelc=Mol_Nelcold; 
%                 Mol_N2pelc=Mol_N2pelcold; Mol_Npelc=Mol_Npelcold; Mol_e=Mol_eold;
            else
                
            end
            break;
        end

    end
    
    Tv_N2X= get_Tvib(Mol_N2vib,vib_lad_N2(:,1),Tv);

    if abs(imag(Ttr))>0
        Ttr=Ttrold; Te=Teold;
        Mol_N2vib=Mol_N2vibold;   Mol_N2elc=Mol_N2elcold; Mol_Nelc=Mol_Nelcold; 
        Mol_N2pelc=Mol_N2pelcold; Mol_Npelc=Mol_Npelcold; Mol_e=Mol_eold;
    end

    if isnan(Ttr)==1
        b=1;
    end
    Hh0=UHh0/U;
    He0=UHe0/U;
    if Mol_e~=0
        a=11;
    end
    if Mol_e==0
        Te=Teold;
    end
end

function Moms=calc_Moms(DenSp,Ttr,Te,U) % J/m3
    NA=6.02214076e23; kb= 1.380649e-23; Runi=NA*kb; nSp=5;
    molwSp=[0.0280134; 0.0140067;  0.0280129; 0.0140062; 0.0005486e-3]; %kg/mol
    RSp=Runi./molwSp; %J/(K*kg) 

    Moms = sum(DenSp(1:nSp-1).*RSp(1:nSp-1).*Ttr) + DenSp(nSp)*RSp(nSp)*Te +sum(DenSp)*U*U;
end
    
function He0=calc_He0(DenSp,Mol_e,U,Te) % J/m3
    kb= 1.380649e-23;  NA=6.02214076e23;
    num_e=Mol_e*NA;    nSp=5;
    He0  = 3/2*num_e*kb*Te + num_e*kb*Te + DenSp(nSp)*U*U/2;
end



