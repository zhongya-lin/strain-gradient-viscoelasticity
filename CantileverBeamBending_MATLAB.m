clear,close all
syms x a b c d e f g h m k s z r El cl Al tau chi e0 e1 ce q ps L b_h b_w
assume(e0>0); assume(e1>0); assume(tau>0); assume(chi>0); assume(q>0); assume(L>0); 
assume(El>0); assume(Al>0); assume(cl>0); assume(z>0); assume(r>0); assume(g>0);
assume(h>0); assume(m>0); assume(k>0); assume(ce>0); 
e1=10.0; e0=10.0;  q=1e-3; L=10.0;

tau = 100;
chi=0.01*tau; 
b_h = 1.0;
b_w = b_h;
r= b_h *b_w;
z=(b_w*b_h^3)/12.0;

q = q./s;

data = [];

% % % % % % Deflection. different time with different kg/tg
i = 2;
x = L;  % % for cantilever
ce = b_h.^2/10;
ratio = (1:1:400);
time = ratio*chi;

data(:,1) = ratio;
for tau = 100*chi
    
    El = e0./s + e1.*tau./(1+tau.*s);
    cl = ce * (e0./s + e1.*chi./(1+chi.*s))/s./(e0./s + e1.*tau./(1+tau.*s));
    Al = s.*cl.*El;
    
    g = s.*El.*z;
    h = s.*Al.*z;
    m = s.*Al.*r;
    k = sqrt((g+m)/h);

% %         % % % % % w''(0)=0,  w'''(L)=0, cantilever bending. Now used
        a = (1/2).*h.*(g+m).^(-3).*(2.*h.*q+g.*L.^2.*q+L.^2.*m.*q);
        b = (-1/2).*((-1)+exp(1).^(2.*k.*L)).*(1+exp(1).^(2.*k.*L)).^(-1).*(g+m).^(-2).*(h.^(-1).*(g+m)).^(-1/2).*(2.*h+g.*L.^2+L.^2.*m).*q;
        c = (-1/4).*(g+m).^(-2).*((-2).*h.*q+(-1).*g.*L.^2.*q+(-1).*L.^2.*m.*q);
        d = (-1/6).*L.*(g+m).^(-1).*q;
        e = 2.*exp(1).^((-1).*k.*L).*(h.^(-1).*(g+m)).^(5/2).*((-1).*exp(1).^(k.*L).*(h.^(-1).*(g+m)).^(5/2).*((-12).*h.^(-1).*(g+m).^2+12.*exp(1).^((-1).*k.*L).*L.*(g+m).*(h.^(-1).*(g+m)).^(3/2))+(-1).*exp(1).^((-1).*k.*L).*(h.^(-1).*(g+m)).^(5/2).*((-12).*h.^(-1).*(g+m).^2+(-12).*exp(1).^(k.*L).*L.*(g+m).*(h.^(-1).*(g+m)).^(3/2))).^(-1).*((-6).*L.^2.*q+6.*((1/2).*L.^2.*q+(-1).*h.*(g+m).^(-1).*q));
        f = (-1/2).*exp(1).^(2.*k.*L).*(1+exp(1).^(2.*k.*L)).^(-1).*h.*(g+m).^(-3).*(2.*h+g.*L.^2+L.^2.*m).*q;
        
    ps = q./24/(g+m) *x.^4;
    fs =  vpa(a + b.*x + c.*x.^2 + d.*x.^3 + e.*exp(k.*x) + f.*exp(-k.*x) + ps);

% % % %         cantilever beam
    nfs = fs / (s*q*L^4 /8/e0/z);

    efs = matlabFunction(nfs);

    eular_r = vpa(euler_inversion(efs, time));
    data(:,i) = eular_r;
    
    figure(1);
    subplot(1,1,1);
    plot(time, data(:,i), 'r-.');

    i=i+1;
end

csvwrite('C:/Users/Lin/Desktop/euler_cantilever_10-1.csv', data)
