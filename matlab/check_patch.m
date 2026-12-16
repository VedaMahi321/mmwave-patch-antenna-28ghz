function check_patch
% Independent base-MATLAB check of the patch design equations and the array model.
% Balanis, Antenna Theory, 4th ed., ch. 14; Pozar, Microwave Engineering, 4th ed., sec. 3.8.
c0 = 299792458;
eeff = @(er,h,w) (er+1)/2 + (er-1)/2*(1+12*h/w)^-0.5;
wid  = @(f,er) c0/(2*f)*sqrt(2/(er+1));
dl   = @(h,w,ee) 0.412*h*(ee+0.3)*(w/h+0.264)/((ee-0.258)*(w/h+0.8));
len  = @(f,er,h,w) c0/(2*f*sqrt(eeff(er,h,w))) - 2*dl(h,w,eeff(er,h,w));

% 1. Balanis Example 14.1
f=10e9; er=2.2; h=0.1588e-2;
w=wid(f,er); ee=eeff(er,h,w); d=dl(h,w,ee); l=len(f,er,h,w);
assert(abs(w-1.186e-2)<2e-5 && abs(ee-1.972)<2e-3 && abs(d-0.081e-2)<2e-5 && abs(l-0.906e-2)<3e-5, 'Balanis 14.1');

% 2. 28 GHz design and resonance round trip
f=28e9; h=0.254e-3; w=wid(f,er); l=len(f,er,h,w); ee=eeff(er,h,w);
fr = c0/(2*(l+2*dl(h,w,ee))*sqrt(ee));
assert(abs(fr-f)/f<1e-9, 'resonance');

% 3. edge resistance (Balanis 14-17, G1 and G12 by numerical integration) and inset depth
k0=2*pi*f/c0;
g1 = integral(@(t) (sin(k0*w/2*cos(t))./cos(t)).^2.*sin(t).^3, 0, pi)/(120*pi^2);
g12= integral(@(t) (sin(k0*w/2*cos(t))./cos(t)).^2.*besselj(0,k0*l*sin(t)).*sin(t).^3, 0, pi)/(120*pi^2);
redge = 1/(2*(g1+g12));
y0 = l/pi*acos(sqrt(50/redge));
assert(abs(redge*cos(pi*y0/l)^2-50)<1e-9, 'inset');

% 4. microstrip synthesis round trip (Pozar 3.195-3.197)
for erx=[2.2 3.66 4.4]
  for z0=[35 50 75 100]
    hh=0.254e-3; wf=msw(z0,erx,hh);
    assert(abs(msz(wf,erx,hh)-z0)/z0<0.02, 'microstrip');
  end
end

% 5. array: steering puts the peak where asked; directivity 2N for half-space isotropic elements
th = linspace(-pi/2,pi/2,18001);
for t0 = deg2rad([0 15 30 45])
  af = afn(th,4,0.5,-pi*sin(t0));
  [~,k]=max(af); assert(abs(rad2deg(th(k)-t0))<0.05, 'steering');
end
for n=[2 4 8]
  [T,P]=ndgrid(linspace(0,pi/2,2001), linspace(0,2*pi,361));
  af = afn(asin(sin(T).*cos(P)), n, 0.5, 0); u = af.^2;
  prad = trapz(linspace(0,2*pi,361), trapz(linspace(0,pi/2,2001), u.*sin(T),1));
  D = 10*log10(4*pi*max(u(:))/prad);
  assert(abs(D-10*log10(2*n))<0.1, 'directivity');
end
fprintf('check_patch: all checks passed (W = %.3f mm, L = %.3f mm, R_edge = %.1f ohm, y0 = %.3f mm)\n', ...
        w*1e3, l*1e3, redge, y0*1e3);
end

function a = afn(th,n,dl,beta)
psi = 2*pi*dl*sin(th)+beta;
a = ones(size(psi)); m = abs(sin(psi/2))>1e-12;
a(m) = abs(sin(n*psi(m)/2)./(n*sin(psi(m)/2)));
end

function w = msw(z0,er,h)
A = z0/60*sqrt((er+1)/2) + (er-1)/(er+1)*(0.23+0.11/er);
B = 377*pi/(2*z0*sqrt(er));
wh = 8*exp(A)/(exp(2*A)-2);
if wh>2
  wh = 2/pi*(B-1-log(2*B-1)+(er-1)/(2*er)*(log(B-1)+0.39-0.61/er));
end
w = wh*h;
end

function z = msz(w,er,h)
ee=(er+1)/2+(er-1)/2/sqrt(1+12*h/w); u=w/h;
if u<=1, z=60/sqrt(ee)*log(8/u+u/4); else, z=120*pi/(sqrt(ee)*(u+1.393+0.667*log(u+1.444))); end
end
