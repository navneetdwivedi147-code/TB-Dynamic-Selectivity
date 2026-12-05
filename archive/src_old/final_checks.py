import math
g = 9.80665; R = 287.05287; gamma = 1.4

# ---- 1. Table 5 airliner (850 km/h, 35 kft) ----
v = 850/3.6
T = 288.15 - 0.0065*10668; p = 101325*(T/288.15)**5.25579
rho = p/(R*T); M = v/math.sqrt(gamma*R*T)
Cd3 = 0.022 + 20*max(0, M*math.cos(math.radians(32)) - 0.78*math.cos(math.radians(32)))**4
Paero = 0.5*rho*122*Cd3*v**3
C_ind = 2*0.040*g*g/(rho*v*122)
Pind70 = C_ind*70000**2
print(f"[1] Table5 airliner: Paero={Paero/1e6:.3f} MW (paper 6.706), Pind(70t)={Pind70/1e6:.3f} MW (paper 3.448)")

# ---- 2. Eq.(9) continuity at M=1 ----
factor = math.exp(-((1.0-1.05)/0.08)**2)
print(f"[2] Eq.(9) supersonic term at M=1 = {factor:.4f} x dCd  -> jump of {factor:.4f}*dCd (zero only if dCd=0)")

# ---- 3. HESS energy check (Sec 11.3, Eq 33-34) ----
E_HPP = 18371.3 * 280 / 1e3   # MWh (usable)
E_HEP = 30432.8 * 500 / 1e3
E_climb = 18371.3 * 155870 / 3.6e9  # MWh from 155.87 kJ/kg
print(f"[3] HPP: 280 Wh/kg x 18371 kg = {E_HPP:.3f} MWh; climb energy {E_climb:.3f} MWh (paper 5.144)")
print(f"    HEP: 500 Wh/kg x 30433 kg = {E_HEP:.3f} MWh (paper 15.216)")

# ---- 4. Hypercar Proll vs Table 5 ----
v1 = 450/3.6; m = 1500; th = math.radians(33); a_lat = v1**2/1500
q = 0.5*1.225*v1**2*2.0
Crr = 0.015 + 1.2e-6*v1**2
Fn = m*(g*math.cos(th) + a_lat*math.sin(th)) + q*0.05
Proll = Crr*Fn*v1
print(f"[4] Hypercar Proll (Listing1 model) = {Proll/1e3:.1f} kW; Table 5 says 127 kW; Crr at 450 km/h = {Crr:.4f} (race tire ~0.01-0.02)")
