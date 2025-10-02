% by Shireen fathy
td=juliandate(2025,1,1,11,59,28);
[R, V]=COE2RV(6778,0.000135,0,0,51.64,0);
mu = 398600.4418;               % Standard Gravitational Parameter
Re = 6378.137;                  % Earth Radius
hff=figure(Color='w');
cla;
hold on
axis 'equal'
view(30, 0);
[Xe,Ye,Ze] = sphere(100);
earth = surf(Re*Xe, Re*Ye, -Re*Ze, 'FaceColor', 'none', 'EdgeColor', 0.5*[1 1 1]); axis off;
gmst20 = 4.89496121282306;
if ~isempty(gmst20)
    hgx = hgtransform;
    set(earth, 'Parent', hgx);
end
image_file = 'EARTH.jpg';
cdata = imread(image_file);
set(earth, 'FaceColor', 'texturemap', 'CData', cdata, 'FaceAlpha', 1, 'EdgeColor', 'none');
hold on; rotate3d on; view(0,0);
E = norm(V)^2/2 - mu/norm(R);
a = -mu/(2*E);
n = sqrt(abs(mu/abs(a^3)));
T = abs(2*pi/n)*100;
num=1;
options = odeset('reltol', 1.e-8, ...
    'abstol', 1.e-8);
X0=[R';V'];
[t, State] = ode45(@(t,y) dEOM(t,y,td),1:1:T, X0, options);
xv = State(:,1);
yv = State(:,2);
zv = State(:,3);
plot3(xv,yv,zv,'r');
t0=1;
dt=100;
view(90, 0);
TF=(1/86400)*(length(xv)-1)+td;
set(hgx, 'Matrix', makehgtform('zrotate', gmst2(TF-2400000.5)));
while(ishandle(hff))
    [R,V,State]=satOrbit2(R,V,t0,t0+dt,td);
    td=td+dt/86400;
    theta=gmst2(td-2400000.5);
    plot3(State(:,1),State(:,2),State(:,3),'.r')
     set(hgx,'Matrix', makehgtform('zrotate',theta));
     uicontrol('Style','text','String',['epoch : ',string(datetime(td,'convertfrom','juliandate'))],'Units','normalized','Position',[0.07 0.02 0.7 0.06],...,
      'BackgroundColor','white','ForegroundColor','red','FontSize',12,'fontweight','bold');
     drawnow

end
function [rm,vm,State]=satOrbit2(R0,V0,t0,tf,td)
options = odeset('reltol', 1.e-8, ...
    'abstol', 1.e-8);
X0=[R0';V0'];
[~, State] = ode45(@(t,y) dEOM(t,y,td),t0:1:tf, X0, options);
rm=[State(length(State),1) State(length(State),2) State(length(State),3)];
vm=[State(length(State),4) State(length(State),5) State(length(State),6)];
end
function [dydt]=dEOM(t,y,JD0)
x1 = y(1);
y1 = y(2);
z1 = y(3);
ae = 6378;             
GM = 398600.44189;
r1 = norm(y(1:3));
wE = [ 0 0 7.2921159e-5]';
A =0.7854 ;
alt = r1 - ae;
rho = A2atmosphere(alt);
V = y(4:6)' ;
Vrel = V - cross(wE,y(1:3)');
vrel = norm(Vrel); %Speed relative to the atmosphere (km/s)
uv = Vrel/vrel; %Relative velocity unit vector
ap = -2.2*A/100*rho*... %Acceleration due to drag (m/s^2)
    (1000*vrel)^2/2*uv; %(converting units of vrel from km/s to m/s)
JD = JD0 + t/86400;
[~, ~, ~,r_S] = solarPosition(JD);
SR=r_S-y(1:3);
SRN=norm(SR);
usr=SR/SRN;
%  rsubdot = -GMS*SR/SRN^3;
nu = los(y(1:3), r_S);
c = 2.998e8; %Speed of light (m/s)
S = 1367; %Solar constant (W/m^2)
%...Satellite data:
CR = 1.8; %Radiation pressure codfficient
m = 850; %Mass (kg)
As = 1; %Frontal area (m^2);
pSR = (nu*(S/c)*CR*As/m/1000)*usr;
J2 =  1.0826353865466185e-03;
ax = -GM/r1^3*x1*(1 ...
   -J2*(3/2)*(ae/r1)^2*(5*(z1/r1)^2-1));
ay = y1/x1*ax;
az = -GM/r1^3*z1*(1 ...
   +J2*(3/2)*(ae/r1)^2*(3-5*(z1/r1)^2));
dydt = [y(4:6);[ax;ay;az]+ap'/1000+pSR];
end

function density = A2atmosphere(z)
%
% ATMOSPHERE calculates density for altitudes from sea level
% through 1000 km using exponential interpolation.
% 
%...Geometric altitudes (km):
h = ...
[ 0 25 30 40 50 60 70 ...
80 90 100 110 120 130 140 ...
150 180 200 250 300 350 400 ...
450 500 600 700 800 900 1000];
%...Corresponding densities (kg/m^3) from USSA76:
r = ...
[1.225 4.008e-2 1.841e-2 3.996e-3 1.027e-3 3.097e-4 8.283e-5 ...
1.846e-5 3.416e-6 5.606e-7 9.708e-8 2.222e-8 8.152e-9 3.831e-9 ...
2.076e-9 5.194e-10 2.541e-10 6.073e-11 1.916e-11 7.014e-12 2.803e-12 ...
1.184e-12 5.215e-13 1.137e-13 3.070e-14 1.136e-14 5.759e-15 3.561e-15];
...Scale heights (km):
H = ...
[ 7.310 6.427 6.546 7.360 8.342 7.583 6.661 ...
5.927 5.533 5.703 6.782 9.973 13.243 16.322 ...
21.652 27.974 34.934 43.342 49.755 54.513 58.019 ...
60.980 65.654 76.377 100.587 147.203 208.020];
%...Handle altitudes outside of the range:
if z > 1000
z = 1000;
elseif z < 0
z = 0;
end
%...Determine the interpolation interval:
for j = 1:27
if z >= h(j) && z < h(j+1)
i = j;
end
end
if z == 1000
i = 27;
end
%...Exponential interpolation:
density = r(i)*exp(-(z - h(i))/H(i));
% density=interp1(h,r,z);
end %atmopshere

function [lamda, eps, u,r_S] = solarPosition(jd)
%
% This function alculates the geocentric equatorial position vector
% of the sun, given the julian date.
%
% –––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––––
%...Astronomical unit (km):
AU = 149597870.691;
%...Julian days since J2000:
n = jd - 2451545;
%...Julian centuries since J2000:
%...Mean anomaly (deg{:
M = 357.528 + 0.9856003*n;
M = mod(M,360);
%...Mean longitude (deg):
L = 280.460 + 0.98564736*n;
L = mod(L,360);
%...Apparent ecliptic longitude (deg):
lamda = L + 1.915*sind(M) + 0.020*sind(2*M);
lamda = mod(lamda,360);
%...Obliquity of the ecliptic (deg):
eps = 23.439 - 0.0000004*n;
%...Unit vector from earth to sun:
u = [cosd(lamda); sind(lamda)*cosd(eps); sind(lamda)*sind(eps)];
%...Distance from earth to sun (km):
rS = (1.00014 - 0.01671*cosd(M) - 0.000140*cosd(2*M))*AU;
%...Geocentric position vector (km):
r_S = rS*u;
end %solar_position

function light_switch = los(r_sat, r_sun)
%
% This function uses the ECI position vectors of the satellite (r_sat)
% and the sun (r_sun) to determine whether the earth is in the line of
% sight between the two.
%
RE = 6378; %Earth’s radius (km)
rsat = norm(r_sat);
rsun = norm(r_sun);
%...Angle between sun and satellite position vectore:
theta = acosd(dot(r_sat, r_sun)/rsat/rsun);
%...Angle between the satellite position vector and the radial to the point
% of tangency with the earth of a line from the satellite:
theta_sat = acosd(RE/rsat);
%...Angle between the sun position vector and the radial to the point
% of tangency with the earth of a line from the sun:
theta_sun = acosd(RE/rsun);
%...Determine whether a line from the sun to the satellite
% intersects the earth:
if theta_sat + theta_sun <= theta
light_switch = 0; %yes
else
light_switch = 1; %no
end
end %los
function gmst2ime = gmst2(Mjd_UT1)
Secs = 86400;                       % Seconds per day
MJD_J2000 = 51544.5;
Mjd_0 = floor(Mjd_UT1);
UT1   = Secs*(Mjd_UT1-Mjd_0);       % [s]
T_0   = (Mjd_0  -MJD_J2000)/36525;
T     = (Mjd_UT1-MJD_J2000)/36525;
gmst2  = 24110.54841 + 8640184.812866.*T_0 + 1.002737909350795.*UT1...
    + (0.093104-6.2e-6.*T).*T.*T;  % [s]
gmst2ime = 2*pi*Frac2(gmst2/Secs);
end
function res = Frac2(x)

            res = x-floor(x);

        end