function []=get_Temp_avg(Ttr,T_elc,Te, ...
                    vib_lad_N2,elc_lad_N2,elc_lad_N,elc_lad_N2p,elc_lad_Np, ...
                    Mol_N2vib,Mol_N2elc,Mol_Nelc,Mol_N2pelc,Mol_Npelc)
    NA=6.02214076e23; kb=1.3806488e-23;% J/K
    
    vib_lad_N2(:,1)=vib_lad_N2*(1/NA);
    ev_avg=sum(Mol_N2vib.*vib_lad_N2)./sum(Mol_N2vib);
    
%     Tvib=500;
    ev_Tv=sum(vib_lad_N2.*exp(-(vib_lad_N2-vib_lad_N2(1))/kb/Tvib))/sum(exp(-vib_lad_N2/kb/Tvib));

    while abs(ev_avg-ev_Tv)/ev_avg>1e-10
        error=ev_avg-ev_Tv;
        Tvp=Tvib+Tvib*0.001;
        ev_Tvp=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tvp))/sum(exp(-vib_lad_N2/kb/Tvp));
        errornew=ev_avg-ev_Tvp;
        dedTv=(errornew-error)/(Tvib*0.001);
        Tvib=Tvib-1e-2*error/dedTv;
        ev_Tv=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tvib))/sum(exp(-vib_lad_N2./kb/Tvib));
        if Tvib>10000000
            a=11;
        end
    end

    
    while abs(ev_avg-ev_Tv)/ev_avg>1e-10
        error=ev_avg-ev_Tv;
        Tvp=Tvib+Tvib*0.001;
        ev_Tvp=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tvp))/sum(exp(-vib_lad_N2/kb/Tvp));
        errornew=ev_avg-ev_Tvp;
        dedTv=(errornew-error)/(Tvib*0.001);
        Tvib=Tvib-1e-2*error/dedTv;
        ev_Tv=sum(vib_lad_N2.*exp(-vib_lad_N2./kb/Tvib))/sum(exp(-vib_lad_N2./kb/Tvib));
        if Tvib>10000000
            a=11;
        end
    end





    
end
