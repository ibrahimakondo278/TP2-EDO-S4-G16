// TP2 - EDO scalaires : Euler (fourni), Heun et RK4 (completes).
// Conventions du sujet : les k_i sont des pentes ; N+1 valeurs de a a b.
function [t,y,nfev] = integrer_edo(f,a,b,y0,N,methode)
    if size(N,"*")<>1 then error("N doit etre scalaire"); end
    if isnan(N) | isinf(N) then error("N doit etre fini"); end
    if N<=0 | N<>floor(N) then error("N doit etre entier positif"); end
    if b<=a then error("Il faut b>a"); end
    h=(b-a)/N;
    t=a+(0:N)*h;
    y=zeros(1,N+1); y(1)=y0; nfev=0;
    for k=1:N
        tk=t(k); yk=y(k);
        select methode
        case "euler" then
            y(k+1)=yk+h*f(tk,yk);
            nfev=nfev+1;
        case "heun" then
            // Heun : k1 et k2 sont des pentes (sans facteur h).
            k1=f(tk,yk);
            ytilde=yk+h*k1;          // predicteur d'Euler
            k2=f(tk+h,ytilde);       // pente en fin de pas
            y(k+1)=yk+h/2*(k1+k2);
            nfev=nfev+2;
        case "rk4" then
            // RK4 classique : quatre pentes, temps intermediaires tk+h/2.
            k1=f(tk,yk);
            k2=f(tk+h/2,yk+h*k1/2);
            k3=f(tk+h/2,yk+h*k2/2);
            k4=f(tk+h,yk+h*k3);
            y(k+1)=yk+h/6*(k1+2*k2+2*k3+k4);
            nfev=nfev+4;
        else
            error("Methode inconnue : euler, heun ou rk4 attendue");
        end
    end
endfunction

function p = ordre_edo(Eh,Eh2)
    p=%nan;
    if isnan(Eh) | isnan(Eh2) | isinf(Eh) | isinf(Eh2) then return; end
    if Eh>0 & Eh2>0 then p=log(Eh/Eh2)/log(2); end
    // Un nombre fini ne garantit pas un ordre interpretable :
    // verifier aussi stabilite, regime asymptotique et arrondis.
endfunction
