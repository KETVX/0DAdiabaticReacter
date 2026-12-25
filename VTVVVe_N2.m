function [VTVeVV_N2,WAe_VTVe]=VTVVVe_N2(Ttr,Tv,Te, ...
        N2_N2_VT_DR,N2_N_VT_DR,N2_e_Ve_DVe, ...
        E_vib_N2,par_vib_N2,num_N2vib,numSp)
    WAe_VTVe=0;
    NA=6.02214076e23;
    kb= 1.380649e-23; % J⋅K^−1
    %% %%%%%%%%%%%%%%%%%%%% N2-N2 %%%%%%%%%%%%%%%%%%%%%%%%
    % 2022 Fangman cm3/s
    N2_N2_VT_DR=N2_N2_VT_DR*1e-6; % cm3/s convert to m3/(s) 
    row=floor(Ttr/100);
    N2_N2_VT=N2_N2_VT_DR(:,:,row)+(N2_N2_VT_DR(:,:,row+1)-N2_N2_VT_DR(:,:,row)).*(Ttr/100-row);
    SorVT_N2_N2=zeros(length(E_vib_N2),1,'double');

    for i=1: length(E_vib_N2)
        for j=1: i-1
            if N2_N2_VT(i,j)==0
                continue;
            else % for N2(i) → N2(j) 
%                 react  =[par_vib_N2 E_vib_N2(i) 1];
%                 product=[par_vib_N2 E_vib_N2(j) 1];
%                 kback2=N2_N2_VT(i,j)/Keq_DB(Ttr,react,product);

                kback=N2_N2_VT(j,i);
                change=(kback*num_N2vib(j)-N2_N2_VT(i,j)*num_N2vib(i))*numSp(1);
                SorVT_N2_N2(i)=SorVT_N2_N2(i)+change;
                SorVT_N2_N2(j)=SorVT_N2_N2(j)-change;
            end
        end
    end

    %% %%%%%%%%%%%%%%%%%%%%%% N2-N %%%%%%%%%%%%%%%%%%%%%%%%%%
    % 2022 Fangman cm3/s
    N2_N_VT_DR=N2_N_VT_DR*1e-6; % cm3/s convert to m3/(s) 
    N2_N_VT=N2_N_VT_DR(:,:,row)+(N2_N_VT_DR(:,:,row+1)-N2_N_VT_DR(:,:,row)).*(Ttr/100-row);
    SorVT_N2_N=zeros(length(E_vib_N2),1);

    for i=1: length(E_vib_N2)
        for j=1: i-1
            if N2_N_VT(i,j)==0
                continue;
            else
%                 react  =[par_vib_N2 h0Sp(1)+vib_lad_N2(i,1) 1];
%                 product=[par_vib_N2 h0Sp(1)+vib_lad_N2(j,1) 1];
%                 kback=N2_N_VT(i,j)/Keq_DB(Ttr,react,product);

                kback=N2_N_VT(j,i);
                change=(kback*num_N2vib(j)-N2_N_VT(i,j)*num_N2vib(i))*numSp(2);
                SorVT_N2_N(i)=SorVT_N2_N(i)+change;
                SorVT_N2_N(j)=SorVT_N2_N(j)-change;
            end
        end
    end

    %% %%%%%%%%%%%%%%%%%%%%%% VV N2-N2 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % 1996 Armenise cm3/s
    % N2(v) + N2(w) → N2(v-1) + N2(w+1)
    SorVV_N2_N2=zeros(length(E_vib_N2),1);
%     for v=2: length(vib_lad_N2)
%         if v==length(vib_lad_N2)
%             m=v-1;
%         else
%             m=v;
%         end
%         for w= 1:m
% %             deltavT=0.26679-6.99237e-5*Ttr+6.99237e-5*Ttr*Ttr;
% %             R10=exp(-3.24093-14069597/power(Ttr,0.2));
% %             kf=v*R10*exp(deltavT*(v-1))*1e-6;
% %             kb=(w+1)*R10*exp(deltavT*w)*1e-6;
%             deltaVV=6.8/sqrt(Ttr);
%             kf=2.5e-14*v*w*power(Ttr/300,1.5)*exp(-deltaVV*abs(v-w))*...
%             (1.5-0.5*exp(-deltaVV*abs(v-w)))*1e-6;
%             Keq=par_vib_N2(w)/par_vib_N2(v)*exp(-(vib_lad_N2(w)-vib_lad_N2(v))/kb/Ttr);
%             kback=kf/Keq;
% 
%             SorVV_N2_N2(v)=SorVV_N2_N2(v)+(kback*num_N2vib(v-1)*num_N2vib(w+1)-kf*num_N2vib(v)*num_N2vib(w));
%         end
%     end

    %% %%%%%%%%%%%%%%%%%%%%%% Ve N2_e %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     format='Ttr=%10.4f    Te=%10.4f\n';
%     fprintf(format,Ttr,Te);
    % 2014 Laporta cm3/s
    SorVe_N2_e=zeros(length(E_vib_N2),1);
    row=floor(Te/100);
    N2_e_Ve=N2_e_Ve_DVe(:,:,row)+(N2_e_Ve_DVe(:,:,row+1)-N2_e_Ve_DVe(:,:,row)).*(Te/100-row);

%     Teprows=121; JL0=59; JL50=51; JL100=39; 
%     Tlist=N2_e_Ve(1:Teprows,5);
%     [Trow,frac]=find(Te,Tlist);
    for i=1: length(E_vib_N2)
        for j=i: length(E_vib_N2)
            if i==j
                continue;
            else

            change=(N2_e_Ve(j,i)*num_N2vib(j)-N2_e_Ve(i,j)*num_N2vib(i))*numSp(5);
            end
            
            SorVe_N2_e(i)=SorVe_N2_e(i)+change;
            SorVe_N2_e(j)=SorVe_N2_e(j)-change;
        end
    end
    

    %%%%%%%%%%%%%%%%%%%%%%%% total %%%%%%%%%%%%%%%%%%%%%%%%%%%%%  
    VTVeVV_N2= [SorVT_N2_N2   SorVT_N2_N  SorVe_N2_e];

    WAe_VTVe=sum(SorVe_N2_e.*(E_vib_N2(:,1)));
end

function length=dif(i,JL)
    if JL-i<0
        length=0;
    else
        length=JL-i+1;
    end
end

function  [Trow,frac]=find(Ttr,Tlist)
    for i=1:length(Tlist)
        if Ttr<Tlist(i)
            Trow=i-1;
            break
        end
    end
    frac=(Ttr-Tlist(i-1))/(Tlist(i)-Tlist(i-1));
end