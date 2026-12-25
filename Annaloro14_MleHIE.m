function kf=Annaloro14_MleHIE(Ttr, ...
                    mass_rec, E_rec, A1,S1, ... % product energy
                    mass_col, E_pro, A2,S2)

    % 2014 Annaloro analytical expression for rates not included
    % in the papers (Eq.7)
    kb= 1.380649e-23; % J⋅K^−1 = m2*kg/s2/K
    deltaE=E_pro-E_rec; % Threshold energy

    xmin=deltaE/kb/Ttr; 
    miu=mass_rec*mass_col/(mass_rec+mass_col); % Reduced mass
    %A=7.01e21; % m2*eV2
    D=1.8e-58; % m2*J2

    % selection rule
    if abs(A1-A2)<=1 && S1==S2
        if A1==0 && A2==0
            fij=1e-3;
        else
            fij=1e-1;
        end
    else
        fij=1e-3;
    end
%     if deltaE==0
%         kf=0;
%     else
    kf=sqrt(8*kb*Ttr/pi/miu)*D*fij/deltaE/deltaE*(2+xmin)/xmin*exp(-xmin);
%     end
end