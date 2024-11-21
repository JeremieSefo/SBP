%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%                                             %%%
%%% Different SBP operators used in ANM 2016    %%%
%%% ns is the number of boundary points in      %%%
%%% boundary derivative operator (in D2)        %%%
%%% alpha is how huch we can borrow from D2.    %%%
%%%                                             %%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if (ordning==2)     % Andra ordningens metod
    [D1,H,xx,h] = D1_2nd(m, L);
    ordningstyp=' Second order Explicit';
    
    
elseif (ordning==4)  % 
    [MM,BD,D1,H,xx,h] = D1_4th(m, L);
    ordningstyp=' Fourth order Explicit';
    x=x_l+xx;
    
elseif (ordning==6)  % 
    [MM,BD,D1,H,xx,h] = D1_6th(m, L);
    ordningstyp=' Sixth order Explicit';
    x=x_l+xx;
    
elseif (ordning==8)  % 
    [MM,BD,D1,H,xx,h] = D1_8th(m, L);
    ordningstyp=' Eigth order Explicit';
    x=x_l+xx;
    


elseif (ordning == 20) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP2_Upwind(m,L);
    ordningstyp=' Second order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;

elseif (ordning == 30) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP3_Upwind(m,L);
    ordningstyp=' Third order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;

elseif (ordning == 40) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP4_Upwind(m,L);
    ordningstyp=' Fourth order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;
   

elseif (ordning == 50) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP54_Upwind(m,L);
    ordningstyp=' Fift order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;

elseif (ordning == 60) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP6_Upwind(m,L);
    ordningstyp=' Sixth order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;


elseif (ordning == 70) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP7_Upwind(m,L);
    ordningstyp=' Seventh order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;

elseif (ordning == 80) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP8_Upwind(m,L);
    ordningstyp=' Eighth order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;

elseif (ordning == 90) % Upwind, equidistant!
    [Dp,Dm,H,xx,h] = SBP9_Upwind(m,L);
    ordningstyp=' Ninth order upwind (traditional)';
    x=x_l+xx;
    AD=(Dp-Dm)/2;


else
    disp('Operators does not exist');
    
        
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
