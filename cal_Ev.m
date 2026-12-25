function Ev=cal_Ev(Y,vmax)
    Ev=zeros(vmax,1);
    cmntoJ=1.986e-23; % 1 cm-1

    for v=1:vmax
        for i=1:4
            Ev(v)=Ev(v)+Y(i)*power(v-1+0.5,i);
        end
    end
    Ev=Ev.*cmntoJ;
end