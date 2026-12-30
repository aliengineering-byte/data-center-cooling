// Cooling loop of a liquid-cooled server rack.
//
// Written for OpenModelica 1.28 with the Modelica Standard Library 4.0.0. In OMEdit, open this file, choose
// Rack, PumpTrip, LoadStep or ColdPlateNodes and press Simulate. The main results are
//   Tchip   hottest chip, C            Qtot   flow of the pump, L/min
//   Qs      flow of each server, L/min  Tmax   hottest chip of ColdPlateNodes, C
within ;
package RackCooling "Liquid-cooled server rack: node network of a cold plate and one-dimensional loop"

  constant Real pi = Modelica.Constants.pi;
  // 25 % propylene glycol in water at 45 C
  constant Real rho = 1007.21 "kg/m3";
  constant Real cp = 3980.39 "J/kgK";
  constant Real mu = 0.00119927 "Pa s";

  connector In "coolant enters the component"
    Real p "Pa";
    flow Real Q "m3/s";
    input Real T "C";
  end In;

  connector Out "coolant leaves the component"
    Real p "Pa";
    flow Real Q "m3/s";
    output Real T "C";
  end Out;

  function dpTube "pressure loss of a smooth tube (Churchill 1977) with minor losses"
    input Real Q "m3/s";
    input Real L "m";
    input Real D "m";
    input Real K "loss coefficient of bends, tees and ports";
    output Real dp "Pa";
  protected
    Real u;
    Real Re;
    Real A;
    Real B;
    Real f "Darcy friction factor";
  algorithm
    u := 4*Q/(pi*D^2);
    Re := max(rho*abs(u)*D/mu, 1.0);
    A := (2.457*log((Re/7)^0.9))^16;
    B := (37530/Re)^16;
    f := 8*((8/Re)^12 + 1/(A + B)^1.5)^(1/12);
    dp := (f*L/D + K)*rho*u*abs(u)/2;
  end dpTube;


  // ------------------------------------------------------------------ one chip in detail

  model ColdPlateNodes "chip, lid, copper base and coolant as nodes and conductors"
    import HT = Modelica.Thermal.HeatTransfer;
    parameter Integer n = 10 "cells per side of the plate";
    parameter Integer nd = 8 "cells per side of the die";
    parameter Integer o = 1 "cells between the edge of the plate and the die";
    parameter Real P = 1000 "heat of the chip, W";
    parameter Real Tin = 40 "coolant inlet, C";
    parameter Real Q = 5e-5 "coolant flow, m3/s (3 L/min)";
    // conductors of one cell, W/K
    parameter Real Gdl = 1.7112086 "die to lid: silicon, solder, half the lid";
    parameter Real Glb = 1.5234375 "lid to base: half the lid, grease, half the base";
    parameter Real Gbf = 1.72098 "base to coolant: half the base, fins and film";
    parameter Real Gd = 0.08525 "sideways in the die";
    parameter Real Gl = 0.78 "sideways in the lid";
    parameter Real Gb = 1.17 "sideways in the base";
    // heat capacities of one cell, J/K
    parameter Real Cd = 0.03196875 "die";
    parameter Real Cl = 0.1725 "lid";
    parameter Real Cb = 0.344655 "base and fins";
    parameter Real Cf = 0.19965155 "coolant";
    HT.Components.HeatCapacitor die[nd, nd](each C = Cd, each T(start = Tin + 273.15, fixed = true));
    HT.Components.HeatCapacitor lid[n, n](each C = Cl, each T(start = Tin + 273.15, fixed = true));
    HT.Components.HeatCapacitor base[n, n](each C = Cb, each T(start = Tin + 273.15, fixed = true));
    HT.Components.ThermalConductor dieLid[nd, nd](each G = Gdl);
    HT.Components.ThermalConductor lidBase[n, n](each G = Glb);
    HT.Components.ThermalConductor film[n, n](each G = Gbf);
    HT.Components.ThermalConductor dieX[nd - 1, nd](each G = Gd);
    HT.Components.ThermalConductor dieY[nd, nd - 1](each G = Gd);
    HT.Components.ThermalConductor lidX[n - 1, n](each G = Gl);
    HT.Components.ThermalConductor lidY[n, n - 1](each G = Gl);
    HT.Components.ThermalConductor baseX[n - 1, n](each G = Gb);
    HT.Components.ThermalConductor baseY[n, n - 1](each G = Gb);
    HT.Sources.FixedHeatFlow heat[nd, nd](each Q_flow = P/nd^2);
    HT.Sources.PrescribedTemperature coolant[n, n];
    Real Tf[n, n](each start = Tin + 273.15, each fixed = true) "coolant along the channels, K";
    Real Tmax "hottest die node, C";
    Real Tout "coolant outlet, C";
  equation
    // through the layers
    for i in 1:nd loop
      for j in 1:nd loop
        connect(heat[i, j].port, die[i, j].port);
        connect(die[i, j].port, dieLid[i, j].port_a);
        connect(dieLid[i, j].port_b, lid[i + o, j + o].port);
      end for;
    end for;
    for i in 1:n loop
      for j in 1:n loop
        connect(lid[i, j].port, lidBase[i, j].port_a);
        connect(lidBase[i, j].port_b, base[i, j].port);
        connect(base[i, j].port, film[i, j].port_a);
        connect(film[i, j].port_b, coolant[i, j].port);
      end for;
    end for;
    // sideways in the die, the lid and the base
    for i in 1:nd - 1 loop
      for j in 1:nd loop
        connect(die[i, j].port, dieX[i, j].port_a);
        connect(dieX[i, j].port_b, die[i + 1, j].port);
        connect(die[j, i].port, dieY[j, i].port_a);
        connect(dieY[j, i].port_b, die[j, i + 1].port);
      end for;
    end for;
    for i in 1:n - 1 loop
      for j in 1:n loop
        connect(lid[i, j].port, lidX[i, j].port_a);
        connect(lidX[i, j].port_b, lid[i + 1, j].port);
        connect(lid[j, i].port, lidY[j, i].port_a);
        connect(lidY[j, i].port_b, lid[j, i + 1].port);
        connect(base[i, j].port, baseX[i, j].port_a);
        connect(baseX[i, j].port_b, base[i + 1, j].port);
        connect(base[j, i].port, baseY[j, i].port_a);
        connect(baseY[j, i].port_b, base[j, i + 1].port);
      end for;
    end for;
    // the coolant flows in the direction of i and carries its heat to the next cell
    for i in 1:n loop
      for j in 1:n loop
        coolant[i, j].T = Tf[i, j];
        Cf*der(Tf[i, j]) = rho*cp*Q/n*((if i == 1 then Tin + 273.15 else Tf[max(i - 1, 1), j]) - Tf[i, j])
          + film[i, j].Q_flow;
      end for;
    end for;
    Tmax = max(die.T) - 273.15;
    Tout = sum(Tf[n, :])/n - 273.15;
    annotation(experiment(StopTime = 30, Interval = 0.05));
  end ColdPlateNodes;


  // ------------------------------------------------------------------ parts of the loop

  model Tube "tube, hose or manifold section: pressure loss and transport of heat"
    In a;
    Out b;
    parameter Real L "m";
    parameter Real D "m";
    parameter Real K = 0 "minor losses";
    parameter Real kQ = 0 "quick disconnects, Pa/(m3/s)2";
    parameter Integer n = 2 "volumes";
    parameter Real T0 = 42 "start temperature, C";
    Real T[n](each start = T0, each fixed = true);
  equation
    a.Q + b.Q = 0;
    a.p - b.p = dpTube(a.Q, L, D, K) + kQ*a.Q*abs(a.Q);
    pi*D^2/4*L/n*der(T[1]) = a.Q*(a.T - T[1]);
    for i in 2:n loop
      pi*D^2/4*L/n*der(T[i]) = a.Q*(T[i - 1] - T[i]);
    end for;
    b.T = T[n];
  end Tube;

  model Halve "splits the flow into two equal branches, one of which is modeled"
    In a;
    Out b;
  equation
    a.p = b.p;
    a.Q + 2*b.Q = 0;
    b.T = a.T;
  end Halve;

  model Twice "joins the two equal branches"
    In a;
    Out b;
  equation
    a.p = b.p;
    2*a.Q + b.Q = 0;
    b.T = a.T;
  end Twice;

  model ChipPlate "one chip on its cold plate: three nodes and five coolant volumes"
    In a;
    Out b;
    input Real load "share of full power";
    parameter Real P = 1000 "W";
    // from the node network
    parameter Real Rdl = 0.0158593 "die to lid, K/W";
    parameter Real Rlb = 0.0065641 "lid to base, K/W";
    parameter Real UA = 172.098 "base to coolant, W/K";
    parameter Real Cd = 2.046 "die, J/K";
    parameter Real Cl = 17.25 "lid, J/K";
    parameter Real Cb = 34.4655 "base and fins, J/K";
    parameter Real Cf = 19.9652 "coolant, J/K";
    parameter Real aL = 188609000.0 "laminar loss of the channels, Pa/(m3/s)";
    parameter Real kH = 1574860000000.0 "ports, Pa/(m3/s)2";
    parameter Real T0 = 45 "start temperature, C";
    Real Td(start = T0 + 10, fixed = true) "die, C";
    Real Tl(start = T0 + 5, fixed = true) "lid, C";
    Real Tb(start = T0 + 3, fixed = true) "base, C";
    Real Tf[5](each start = T0, each fixed = true) "coolant, C";
  equation
    a.Q + b.Q = 0;
    a.p - b.p = aL*a.Q + kH*a.Q*abs(a.Q);
    Cd*der(Td) = P*load - (Td - Tl)/Rdl;
    Cl*der(Tl) = (Td - Tl)/Rdl - (Tl - Tb)/Rlb;
    Cb*der(Tb) = (Tl - Tb)/Rlb - UA*(Tb - sum(Tf)/5);
    Cf/5*der(Tf[1]) = rho*cp*a.Q*(a.T - Tf[1]) + UA/5*(Tb - Tf[1]);
    for i in 2:5 loop
      Cf/5*der(Tf[i]) = rho*cp*a.Q*(Tf[i - 1] - Tf[i]) + UA/5*(Tb - Tf[i]);
    end for;
    b.T = Tf[5];
  end ChipPlate;

  model Server "four chips: two equal branches with two cold plates in series"
    In a;
    Out b;
    input Real load;
    parameter Real kQD = 906485000000.0 "quick disconnect with Kv = 1.2 m3/h";
    Tube hoseIn(L = 1, D = 0.010, K = 1, kQ = kQD);
    Halve half;
    Tube line(L = 1.2, D = 0.006, K = 4);
    ChipPlate first(load = load);
    ChipPlate second(load = load, T0 = 48);
    Twice join;
    Tube hoseOut(L = 1, D = 0.010, K = 1, kQ = kQD, T0 = 50);
  equation
    connect(a, hoseIn.a);
    connect(hoseIn.b, half.a);
    connect(half.b, line.a);
    connect(line.b, first.a);
    connect(first.b, second.a);
    connect(second.b, join.a);
    connect(join.b, hoseOut.a);
    connect(hoseOut.b, b);
  end Server;

  model Merge "return manifold section: the flow of one server joins the flow of the servers above"
    In up;
    In side;
    Out b;
    parameter Real L "m";
    parameter Real D "m";
    parameter Real K = 0.4;
    Real T(start = 50, fixed = true);
  equation
    up.p = side.p;
    up.Q + side.Q + b.Q = 0;
    up.p - b.p = dpTube(-b.Q, L, D, K);
    pi*D^2/4*L*der(T) = up.Q*(up.T - T) + side.Q*(side.T - T);
    b.T = T;
  end Merge;

  model Cap "closed end of the manifold"
    Out b;
  equation
    b.Q = 0;
    b.T = 50;
  end Cap;

  model Pumps "duty pump that trips and a backup pump that starts after a delay"
    In a;
    Out b;
    parameter Real tTrip = 1e9 "time of the failure, s";
    parameter Real delay = 1e9 "start of the backup after the failure, s";
    parameter Real tau = 0.95 "run-down of the duty pump, s";
    parameter Real ramp = 1 "time of the backup to full speed, s";
    parameter Real pa = 165e3 "pressure at zero flow, Pa";
    parameter Real pb = 19531200000.0 "Pa/(m3/s)2";
    Real w1(start = 1, fixed = true) "speed of the duty pump";
    Real w2 "speed of the backup pump";
    Real w "speed that counts";
  equation
    der(w1) = if time > tTrip then -w1^2/tau else 0;
    w2 = min(1, max(0, (time - tTrip - delay)/ramp));
    w = max(w1, w2);
    a.Q + b.Q = 0;
    b.p - a.p = pa*w^2 - pb*a.Q*abs(a.Q);
    b.T = a.T;
  end Pumps;

  model CDU "heat exchanger to the facility water, with PI control of the supply temperature"
    In a;
    Out b;
    parameter Real Tfac = 32 "facility water, C";
    parameter Real Tset = 40 "coolant supply, C";
    parameter Real UA0 = 8000 "W/K at the two reference flows";
    parameter Real Qs0 = 1.6e-3 "reference flow of the coolant, m3/s";
    parameter Real Qf0 = 1.667e-3 "reference flow of the facility water, m3/s";
    parameter Real Qfmax = 2.5e-3 "facility water with the valve open, m3/s";
    parameter Real Kp = 0.06 "1/K";
    parameter Real Ti = 12 "s";
    parameter Real kHX = 15625000000.0 "pressure loss, Pa/(m3/s)2";
    parameter Real V = 3e-3 "coolant in the exchanger, m3";
    Real T(start = 40, fixed = true) "supply temperature, C";
    Real Ts(start = 40, fixed = true) "sensor, C";
    Real y(start = 0.3, fixed = true) "valve";
    Real I(start = 0.3, fixed = true) "integral part of the controller";
    Real u "signal to the valve";
    Real Qf;
    Real Cs;
    Real Cf;
    Real Cr;
    Real NTU;
    Real eps "effectiveness";
    Real Tg "coolant after the plates, C";
    Real heat "W";
  equation
    a.Q + b.Q = 0;
    a.p - b.p = kHX*a.Q*abs(a.Q);
    // counterflow heat exchanger, effectiveness-NTU method
    Qf = Qfmax*(0.01 + 0.99*y);
    Cs = rho*cp*max(a.Q, 1e-6);
    Cf = 995*4178*Qf;
    NTU = 2*UA0/((Qs0/max(a.Q, 1e-6))^0.7 + (Qf0/Qf)^0.7)/min(Cs, Cf);
    Cr = min(Cs, Cf)/max(Cs, Cf)*0.9999;
    eps = (1 - exp(-NTU*(1 - Cr)))/(1 - Cr*exp(-NTU*(1 - Cr)));
    heat = eps*min(Cs, Cf)*(a.T - Tfac);
    Tg = a.T - heat/Cs;
    V*der(T) = a.Q*(Tg - T);
    b.T = T;
    // sensor, PI controller that does not integrate at the ends of the valve, valve motor
    der(Ts) = (b.T - Ts)/2;
    u = min(1, max(0, I + Kp*(Ts - Tset)));
    der(I) = Kp/Ti*(Ts - Tset) + (u - (I + Kp*(Ts - Tset)))/2;
    der(y) = (u - y)/3;
  end CDU;

  model Vessel "expansion vessel: fixes the pressure at the pump inlet"
    In a;
    Out b;
    parameter Real p0 = 2e5 "Pa";
  equation
    a.p = p0;
    b.p = p0;
    b.T = a.T;
  end Vessel;


  // ------------------------------------------------------------------ complete models

  model Rack "16 servers with 64 chips of 1 kW"
    parameter Integer N = 16 "servers";
    parameter Real D = 0.040 "manifold inner diameter, m";
    parameter Real pitch = 0.1 "distance between two servers, m";
    parameter Real load1 = 1 "share of full power at the start";
    parameter Real load2 = 1 "share of full power after tStep";
    parameter Real tStep = 1e9 "s";
    Real load;
    Pumps pump;
    CDU cdu;
    Vessel vessel;
    Tube toRack(L = 3, D = 0.038, K = 3, T0 = 40);
    Tube fromRack(L = 3, D = 0.038, K = 3, T0 = 50);
    Tube sup[N](each L = pitch, each D = D, each K = 0.2, each n = 1, each T0 = 40) "supply manifold";
    Merge ret[N](each L = pitch, each D = D) "return manifold";
    Cap cap;
    Server server[N](each load = load);
    Real Tchip "hottest die, C";
    Real Qtot "L/min";
    Real Qs[N] "L/min";
    Real heatIn "W";
  equation
    load = if time < tStep then load1 else load2;
    connect(pump.b, toRack.a);
    connect(toRack.b, sup[1].a);
    for i in 1:N - 1 loop
      connect(sup[i].b, sup[i + 1].a);
      connect(ret[i + 1].b, ret[i].up);
    end for;
    for i in 1:N loop
      connect(sup[i].b, server[i].a);
      connect(server[i].b, ret[i].side);
      Qs[i] = 60000*server[i].a.Q;
    end for;
    connect(cap.b, ret[N].up);
    connect(ret[1].b, fromRack.a);
    connect(fromRack.b, cdu.a);
    connect(cdu.b, vessel.a);
    connect(vessel.b, pump.a);
    Tchip = max(server.second.Td);
    Qtot = 60000*pump.a.Q;
    heatIn = 4000*N*load;
    annotation(experiment(StopTime = 300, Interval = 0.5));
  end Rack;

  model PumpTrip "the duty pump trips at 200 s and the backup starts 2 s later"
    extends Rack(pump(tTrip = 200, delay = 2));
    annotation(experiment(StopTime = 230, Interval = 0.05));
  end PumpTrip;

  model LoadStep "all chips step from 30 to 100 % power at 300 s"
    extends Rack(load1 = 0.3, load2 = 1.0, tStep = 300);
    annotation(experiment(StopTime = 600, Interval = 0.25));
  end LoadStep;

end RackCooling;
