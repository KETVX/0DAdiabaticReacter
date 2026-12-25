function [Sor_N2vib_BB, Sor_BB, Radi_BB, QR] = BB_Cal_molecule(data_BB,Ttr,Te, ...
                        Yu,Yl,vumax,vlmax,eladu,eladl,...
                        E_vib,num_N2vib,...
                        E_elc_lad,num_elc,...
                        numSp,massSp,species)

    h=6.62607015e-34; % J⋅Hz^−1
    c=299792458; % m/s
    cmntoJ=1.986e-23; % 1 cm-1
    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
    vu=size(data_BB,1);
    vl=size(data_BB,2);

    Evu=cal_Ev(Yu,vumax);
    Evu=Evu-Evu(1);
    Evl=cal_Ev(Yl,vlmax);
    Evl=Evl-Evl(1);

    par_vib_upper=exp(-Evu./kb/Te);
    par_vib_lower=exp(-Evl./kb/Te);
    par_vib_total_upper=sum(par_vib_upper);
    par_vib_total_lower=sum(par_vib_lower);


    QR=0;
    Sor_BB=zeros(size(E_elc_lad,1),1);
    % wavelength, emission coefficient, absorption coefficient
    Radi_BB=zeros(900,10);
    Sor_N2vib_BB=zeros(length(E_vib),1);
    escape=1.0;
    
%%%%%%%%%%%%%%%%%%%%%%%%%% As a whole %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    par_vib_total_upper=sum(par_vib_upper(1:vu));
    par_vib_total_lower=sum(par_vib_lower(1:vl));
    data_BB(isnan(data_BB))=0;        escape=1;
    
    if strcmp(species,'N2')==1 && eladl==1
        for i=1:vl
            E_vibavg_upper=sum(Evu(1:vu).*par_vib_upper(1:vu)./par_vib_total_upper);
            % vib levels of X state is determined 
            A_total=sum(data_BB(:,i).*par_vib_upper(1:vu))./par_vib_total_upper;
            change=A_total*escape*num_elc(eladu);
            Sor_N2vib_BB(i)=Sor_N2vib_BB(i)+change;
            Sor_BB(eladu)=Sor_BB(eladu)-change;

            Eij=E_vibavg_upper+E_elc_lad(eladu,1)-E_vib(i,1)-E_elc_lad(eladl,1); 
            QR=QR+change*Eij;
        end

    else
        %energy difference between two levels Eu=El (cm-1)
        E_vibavg_upper=sum(Evu(1:vu).*par_vib_upper(1:vu)./par_vib_total_upper);
        E_vibavg_lower=sum(Evl(1:vl).*par_vib_lower(1:vl)./par_vib_total_lower);
        Asum=sum(data_BB,2);
        A_total=sum(Asum.*par_vib_upper(1:vu))./par_vib_total_upper;
        change=A_total*escape*num_elc(eladu);
        Sor_BB(eladu)=Sor_BB(eladu)-change;
        Sor_BB(eladl)=Sor_BB(eladl)+change;

        Eij=E_vibavg_upper+E_elc_lad(eladu,1)-E_vibavg_lower-E_elc_lad(eladl,1); 
        QR=QR+change*Eij;

    end




%%%%%%%%%%%%%%%%%%%%%%%%%% splitted lines %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     k=0;
%     for i=1:vu
%         for j=1:vl
%             if isnan(data_BB(i,j))
%                 break;
%             end
%             % Boltzmann distribution of the transitioned number density
%             num_upper=num_elc(eladu)*par_vib_upper(i)/par_vib_total_upper;
%             num_lower=num_elc(eladl)*par_vib_lower(i)/par_vib_total_lower;
%             change=data_BB(i,j)*escape*num_upper;
% 
% 
%             if strcmp(species,'N2')==1 && eladl==1
%                 % vib levels of X state is determined 
%                 Eij=Evu(i)+E_elc_lad(eladu,1)-E_vib(j,1)-E_elc_lad(eladl,1); 
%                 if Eij<0
%                     continue;
%                 end
%                 Sor_N2vib_BB(i)=Sor_N2vib_BB(i)+change;
%                 Sor_BB(eladu)=Sor_BB(eladu)-change;
% 
%             else
%                 %energy difference between two levels Eu=El (cm-1)
%                 Eij=Evu(i)+E_elc_lad(eladu,1)-Evl(j)-E_elc_lad(eladl,1); 
%                 if Eij<0
%                     continue;
%                 end
%                 Sor_BB(eladu)=Sor_BB(eladu)-change;
%                 Sor_BB(eladl)=Sor_BB(eladl)+change;
%             end
% 
%             % calculate radiance emitted from the transitions
%             lambij=1/Eij*cmntoJ*1e-2; %  wavelength, J to m
%             niu=c/lambij; % frequency niu=c/lambda
% 
%             k=k+1;
%             Radi_BB(k,1)=1/lambij/1e2 ; % wave number  cm-1
%             Radi_BB(k,2)=data_BB(i,j)*num_upper*Eij/4/pi; % emission
% 
%             Radi_BB(k,4)=E_elc_lad(eladu,1)+Evu(i);               % upper level energy
%             Radi_BB(k,5)=E_elc_lad(eladu,2);               % upper level degeneracy
%             Radi_BB(k,6)=num_upper;                     % upper level number density 
% 
%             Radi_BB(k,7)=E_elc_lad(eladl,1)+Evl(j);               % lower level energy
%             Radi_BB(k,8)=E_elc_lad(eladl,2);               % lower level degeneracy 
%             Radi_BB(k,9)=num_lower;                     % lower level number density 
% 
%             Radi_BB(k,3)=PK_Law(niu,Radi_BB(k,:),2); % absorption
% 
%             QR=QR+change*Eij;
% 
%         end
%     end
% 
%     Radi_BB=Radi_BB(1:k,:);
%     [v, ems_coe, abo_coe]=Voigt(0,Radi_BB,numSp,massSp,Ttr,Te,species) ;% emission coefficient W/(m3*cm-1*sr)
%     Radi_BB=[v ems_coe abo_coe];


end

