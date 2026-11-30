// TP2 - EDO : Euler, Heun et RK4 - application completee.
// Executer depuis le dossier contenant les deux fichiers Scilab :
//   exec("TP_02_Application_Etudiant.sce",-1)
clear; clc;
// Le script retrouve ses fichiers meme si le dossier courant est different.
chdir(get_absolute_file_path("TP_02_Application_Etudiant.sce"));
exec("TP_02_Outils_EDO.sci",-1);

methodes=["euler","heun","rk4"]; // methode_id : 1=euler, 2=heun, 3=rk4 (ordre fixe)
cout_pas=[1 2 4];                 // evaluations de f par pas
csvWrite([1;2;3],"TP2_methodes.csv",";",".","%.0f", ..
    "methode_id (1=euler, 2=heun, 3=rk4)");

// Facteur d'amplification R(z), z=lambda*h, pour y'=lambda*y.
function R=facteur_R(z,m)
    select m
    case 1 then R=1+z;
    case 2 then R=1+z+z.^2/2;
    case 3 then R=1+z+z.^2/2+z.^3/6+z.^4/24;
    end
endfunction
// Diagnostic de stabilite a partir de R (cas scalaire).
function s=diag_stab(R)
    if R==0 then
        s="stable (R=0 : equilibre atteint en un pas)";
    elseif abs(R)<1 then
        if R<0 then s="stable (oscillation amortie)";
        else s="stable (decroissance monotone)"; end
    elseif abs(R)==1 then
        s="borne (module constant)";
    else
        if R<0 then s="instable (oscillation amplifiee)";
        else s="instable (croissance monotone)"; end
    end
endfunction

//====================================================================
// Q1/Q2 : controles avant toute etude
//====================================================================
function z=f_test(t,y)
    z=1;
endfunction
function z=f_q1(t,y)
    z=-2*y;
endfunction
function z=f_temps(t,y)
    z=t;
endfunction
[t,y,c]=integrer_edo(f_test,0,1,2,10,"euler");
if max(abs(y-(2+t)))>1d-12 then error("Test constant echoue"); end
mprintf("Test constant Euler : OK, cout=%d\n",c);

tol=1d-12;
q1_attendu=[0.8 0.82 facteur_R(-0.2,3)]; // RK4 : 0.818733333...
q2t_attendu=[0 0.02 0.02];               // y'=t, y(0)=0, h=0.2
controles=[];
mprintf("\n--- Controles Q1/Q2 (tolerance %g) ---\n",tol);
for m=1:3
    // Q1 : un pas de y'=-2y, y0=1, h=0.1
    [t,y,c]=integrer_edo(f_q1,0,0.1,1,1,methodes(m));
    e1=abs(y(2)-q1_attendu(m));
    if e1>tol | c<>cout_pas(m) then error("Q1 echoue : "+methodes(m)); end
    controles=[controles; m 1 y(2) q1_attendu(m) e1 c cout_pas(m)];
    mprintf("%-5s Q1 : y1=%.12f (attendu %.12f), |y1-exp(-0.2)|=%.3e, nfev=%d\n", ..
        methodes(m),y(2),q1_attendu(m),abs(y(2)-exp(-0.2)),c);
    // Q2 : y'=1, y(0)=2, N=10 -> solution 2+t aux noeuds
    [t,y,c]=integrer_edo(f_test,0,1,2,10,methodes(m));
    e2=max(abs(y-(2+t)));
    ok=(e2<=tol) & (t(1)==0) & (abs(t($)-1)<=tol) & (size(y,"*")==11) ..
        & (c==10*cout_pas(m));
    if ~ok then error("Q2 (y''=1) echoue : "+methodes(m)); end
    controles=[controles; m 2 e2 0 e2 c 10*cout_pas(m)];
    mprintf("%-5s Q2 : max|y-(2+t)|=%.1e, t0=%g, tN=%g, longueur=%d, nfev=%d\n", ..
        methodes(m),e2,t(1),t($),size(y,"*"),c);
    // Q2 : controle du temps, y'=t, y(0)=0, un pas h=0.2
    [t,y,c]=integrer_edo(f_temps,0,0.2,0,1,methodes(m));
    e3=abs(y(2)-q2t_attendu(m));
    if e3>tol then error("Q2 (y''=t) echoue : "+methodes(m)); end
    controles=[controles; m 3 y(2) q2t_attendu(m) e3 c cout_pas(m)];
    mprintf("%-5s Q2 : y''=t, y1=%.12f (attendu %g)\n",methodes(m),y(2),q2t_attendu(m));
end
mprintf("Tous les controles Q1/Q2 passent.\n");

//====================================================================
// Q3/Q4 : convergence sur y'=-15y, y(0)=1, t dans [0,1]
//====================================================================
function z=f_decay(t,y)
    z=-15*y;
endfunction
lambda=-15;
// 160 et 320 ajoutes (Q4) pour mieux voir les ordres.
Ns=[5 10 20 40 80 160 320];
nN=size(Ns,"*");
resultats=[];   // numerique : methode_id N h z |R| stable Emax nfev p interpretable
conv_txt=["methode_id" "methode" "N" "h" "z" "R" "abs_R" "stabilite" ..
    "Emax" "nfev" "p_vers_ligne_suivante" "ordre_interpretable"];
Etab=zeros(3,nN); stab=zeros(3,nN);
for m=1:3
    E=zeros(1,nN); cout=E;
    for j=1:nN
        [t,y,c]=integrer_edo(f_decay,0,1,1,Ns(j),methodes(m));
        E(j)=max(abs(y-exp(-15*t)));   // (A) erreur maximale aux noeuds
        cout(j)=c;
    end
    Etab(m,:)=E;
    for j=1:nN
        h=1/Ns(j); z=lambda*h; R=facteur_R(z,m);
        st=bool2s(abs(R)<1); stab(m,j)=st;
        p=%nan; interp="non : pas de ligne suivante";
        if j<nN then
            p=ordre_edo(E(j),E(j+1));
            Rs=facteur_R(lambda/Ns(j+1),m);
            if abs(R)>=1 | abs(Rs)>=1 then
                interp="non : calcul instable";
            elseif min(E(j),E(j+1))<1d-13 then
                interp="non : erreur au niveau de l''arrondi";
            else
                interp="oui";
            end
        end
        ok_ordre=bool2s(part(interp,1:3)=="oui");
        resultats=[resultats; m Ns(j) h z abs(R) st E(j) cout(j) p ok_ordre];
        conv_txt=[conv_txt; string(m) methodes(m) string(Ns(j)) msprintf("%.6g",h) ..
            msprintf("%.6g",z) msprintf("%.6g",R) msprintf("%.6g",abs(R)) diag_stab(R) ..
            msprintf("%.6e",E(j)) string(cout(j)) msprintf("%.4f",p) interp];
    end
end
csvWrite(conv_txt,"TP2_convergence.csv",";");
mprintf("\n--- Convergence y''=-15y (methode N h Emax nfev p stable) ---\n");
for i=1:size(resultats,1)
    mprintf("%-5s N=%3d h=%-7g E=%.3e nfev=%4d p=%7.3f |R|=%.4f %s\n", ..
        methodes(resultats(i,1)),resultats(i,2),resultats(i,3),resultats(i,7), ..
        resultats(i,8),resultats(i,9),resultats(i,5),conv_txt(i+1,12));
end
// Derniere ligne de chaque methode : p=NaN est normal (pas de ligne suivante).

// Figure Q4 : E en fonction de h (log-log), points instables distingues.
hs=1 ./Ns;
fig=scf(1); clf(fig); fig.figure_size=[900 650];
coul=[2 5 3]; // bleu, rouge, vert
mark=["-o","-s","-d"];
hl=[];
for m=1:3
    plot(hs,Etab(m,:),mark(m));
    e=gce(); e=e.children(1); e.foreground=coul(m); e.mark_foreground=coul(m);
    e.mark_background=coul(m); e.thickness=2; hl=[hl e];
end
hx=[];
for m=1:3
    idx=find(stab(m,:)==0);
    if idx<>[] then
        plot(hs(idx),Etab(m,idx),"x");
        e=gce(); e=e.children(1); e.mark_size=12; e.thickness=3;
        e.mark_foreground=1; hx=e;
    end
end
a=gca(); a.log_flags="ll"; a.grid=[1 1]*color("gray");
a.data_bounds=[2d-3 5d-9; 0.3 1d3];
// droites de reference de pente 1, 2 et 4 (guides visuels)
href=[0.003 0.025];
plot(href,0.5*(href/0.025).^1,"--"); e=gce(); hp=e.children(1);
plot(href,0.008*(href/0.025).^2,"--"); e=gce(); hp2=e.children(1);
plot(href,1d-4*(href/0.025).^4,"--"); e=gce(); hp3=e.children(1);
hp.foreground=color("gray40"); hp2.foreground=color("gray40"); hp3.foreground=color("gray40");
legend([hl hx hp],["Euler","Heun","RK4","instable (|R|>1)","pentes 1, 2, 4"],4);
xtitle("Convergence sur y''=-15y, y(0)=1, t dans [0,1] (temps adimensionne)", ..
    "pas h (sans unite)","erreur max aux noeuds E_N (sans unite)");
xs2png(fig,"TP2_fig1_convergence.png");

//====================================================================
// Q5 : comparaison a budget egal (400 evaluations de f)
//====================================================================
Nb=[400 200 100];
budget=[];
mprintf("\n--- Budget egal (400 evaluations) ---\n");
for m=1:3
    [t,y,c]=integrer_edo(f_decay,0,1,1,Nb(m),methodes(m));
    Eb=max(abs(y-exp(-15*t)));
    budget=[budget; m Nb(m) 1/Nb(m) c Eb];
    mprintf("%-5s N=%d h=%g nfev=%d Emax=%.3e\n",methodes(m),Nb(m),1/Nb(m),c,Eb);
end

//====================================================================
// Q6 : stabilite predite puis observee (y'=-15y, h=0.2 et 0.1)
//====================================================================
hq6=[0.2 0.1];
stab_txt=["h" "z" "methode" "R" "abs_R" "comportement_predit" "max_abs_y_numerique" "Emax"];
fig=scf(2); clf(fig); fig.figure_size=[1100 500];
for i=1:2
    N=round(1/hq6(i)); z=lambda*hq6(i);
    subplot(1,2,i);
    tf=linspace(0,1,400); plot(tf,exp(-15*tf),"k-");
    e=gce(); e.children(1).thickness=2;
    for m=1:3
        R=facteur_R(z,m);
        [t,y,c]=integrer_edo(f_decay,0,1,1,N,methodes(m));
        stab_txt=[stab_txt; msprintf("%g",hq6(i)) msprintf("%g",z) methodes(m) ..
            msprintf("%.6g",R) msprintf("%.6g",abs(R)) diag_stab(R) ..
            msprintf("%.6e",max(abs(y))) msprintf("%.6e",max(abs(y-exp(-15*t))))];
        plot(t,y,mark(m));
        e=gce(); e.children(1).foreground=coul(m); e.children(1).mark_foreground=coul(m);
        e.children(1).thickness=2;
    end
    plot(t,exp(-15*t),"k.");
    a=gca(); a.grid=[1 1]*color("gray");
    legend(["exacte e^(-15t)","Euler","Heun","RK4"],1);
    xtitle(msprintf("y''=-15y, h=%g (z=%g)",hq6(i),z),"t (sans unite)","y (sans unite)");
end
xs2png(fig,"TP2_fig2_stabilite.png");
mprintf("\n--- Stabilite Q6 ---\n"); disp(stab_txt);

//====================================================================
// Q7 : diagnostic court, Euler sur y'=-10y, y(0)=1, [0,1]
//====================================================================
function z=f_q7(t,y)
    z=-10*y;
endfunction
Nq7=[4 20]; // h=0.25 (sujet) et h=0.05 (pas amortissant propose)
q7=[];
mprintf("\n--- Q7 : Euler sur y''=-10y ---\n");
for N=Nq7
    h=1/N; R=1-10*h;
    [t,y,c]=integrer_edo(f_q7,0,1,1,N,"euler");
    Eq7=max(abs(y-exp(-10*t)));
    q7=[q7; N h R abs(R) y($) exp(-10) Eq7];
    mprintf("N=%2d h=%-6g R=%-6g |R|=%-6g y(1)=% .4e exact=%.4e Emax=%.3e %s\n", ..
        N,h,R,abs(R),y($),exp(-10),Eq7,diag_stab(R));
end

//====================================================================
// Q8-Q10 : application thermique (modele pedagogique, pas des mesures)
//====================================================================
Cth=1000; H=10; P=100; Ta=20; theta0=20;   // J/K, W/K, W, degC, degC
function z=f_therm(t,theta)
    z=(P-H*(theta-Ta))/Cth;
endfunction
function theta=theta_ref(t,Hval)
    eq=Ta+P/Hval;
    theta=eq+(theta0-eq)*exp(-Hval*t/Cth);
endfunction
theta_inf=Ta+P/H; tau=Cth/H;
mprintf("\n--- Q8 : equilibre %g degC, constante de temps %g s ---\n",theta_inf,tau);

// Q9 : horizon 1000 s, N=100,10,4 (h=10,100,250 s), trois methodes
TD=1000; Nth=[100 10 4];
therm=[]; therm_txt=["methode_id" "methode" "N" "h_s" "z" "R" "comportement_predit" ..
    "Emax_degC" "nfev" "critere_0.1degC"];
for i=1:3
    N=Nth(i); h=TD/N; z=-H*h/Cth;
    for m=1:3
        [t,y,c]=integrer_edo(f_therm,0,TD,theta0,N,methodes(m));
        Eth=max(abs(y-theta_ref(t,H))); R=facteur_R(z,m);
        okc="non"; if Eth<=0.1 then okc="oui"; end
        therm=[therm; m N h z R Eth c];
        therm_txt=[therm_txt; string(m) methodes(m) string(N) string(h) string(z) ..
            msprintf("%.6g",R) diag_stab(R) msprintf("%.6e",Eth) string(c) okc];
    end
end
// Choix : erreur <= 0.1 degC au moindre nombre d'evaluations
iok=find(therm(:,6)<=0.1);
[cmin,k]=min(therm(iok,7)); ch=therm(iok(k),:);
mprintf("\n--- Q9 ---\n"); disp(therm_txt);
mprintf("Choix : %s, N=%d, h=%g s, Emax=%.4f degC, %d evaluations\n", ..
    methodes(ch(1)),ch(2),ch(3),ch(6),ch(7));

// Q10 : sensibilite de la reference a H (8 et 12 W/K) aux temps fixes
tq=[0 100 500 1000];
sens=[];
for Hv=[8 12]
    d=theta_ref(tq,Hv)-theta_ref(tq,10);
    sens=[sens; Hv d max(abs(d))];
end
mprintf("\n--- Q10 : ecarts signes vs H=10 W/K aux temps 0,100,500,1000 s ---\n");
for i=1:2
    mprintf("H=%2d W/K : %8.4f %8.4f %8.4f %8.4f  max|ecart|=%.4f degC\n",sens(i,:));
end
mprintf("Erreur numerique du calcul choisi : %.4f degC (aux noeuds du maillage)\n",ch(6));

mprintf("\nFichiers CSV et figures PNG ecrits dans : %s\n",pwd());
