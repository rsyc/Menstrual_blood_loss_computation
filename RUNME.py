#!/usr/bin/python
import numpy as np
import matplotlib.pyplot as plt
import VesselDefinition as params
import FunctionDefinitions as funcs
import sys
sys.set_int_max_str_digits(10000)
%matplotlib qt  


SteadyFlow=params.SteadyFlow#*BaselineResistance/TotalResistance
print("Total flow loss through straight SAs (mm^3/s):", SteadyFlow)
## Calculate total resistance of the system and compare to baseline (flow decreases by this factor as resistance increases assuming a constant driving pressure)
'''params.vessels['number'][4] = 30 # 30 of SAs
[TotalResistance,resistance]=funcs.total_resistance(params.vessels,params.SA_IVS)
#[BaselineResistance,BaselineVenous]=funcs.total_resistance(params.vessels_bl,params.SA_IVS_bl)
Pressure_drop_30 = SteadyFlow * TotalResistance # in Pa
Pressure_drop_mmHg_30 = Pressure_drop_30/133.322'''

params.vessels['number'][3] = 100 # 100 of SAs
[TotalResistance,resistance,Resistance_noSA]=funcs.total_resistance(params.vessels,params.SA_IVS)
Pressure_drop_100 = SteadyFlow * TotalResistance # in Pa
Pressure_drop_mmHg_100 = Pressure_drop_100/133.322

#Mean_pressure_drop = (Pressure_drop_30 + Pressure_drop_100)/2
#Mean_pressure_drop_mmHg = (Pressure_drop_mmHg_30 + Pressure_drop_mmHg_100)/2

#  Here we consider the spiral shape for the SAs and the additional resistance created due to their shape:
[Inlet_pressure,SA_pressure] = funcs.Flow_driven(SteadyFlow,resistance,Resistance_noSA)
print("flow through one SA (mm^3/s):", SteadyFlow/params.vessels['number'][-1])
print("Total flow loss through all (spiral) SAs (mm^3/s):", SteadyFlow)
print("Pressure drop through SAs (pa):", SA_pressure)
print("Pressure drop through SAs (mmhg):", SA_pressure/133.322)
print("Pressure At the inlet (pa):", Inlet_pressure)
print("Pressure At the inlet (mmHg):", Inlet_pressure/133.322)
'''
# lets' double check that if we use the pressure driven methode, we get similar results (Sanity Check)
[SA_flow, SA_pressure] = funcs.Pressure_driven(Inlet_pressure,resistance,Lower_limit=0.001, upper_limit=25)
print("flow through one SA (mm^3/s):", SA_flow)
print("Total flow loss through all (spiral) SAs (mm^3/s):", params.vessels['number'][3]*SA_flow)
print("Pressure drop through SAs (pa):", SA_pressure)
print("Pressure At the inlet (pa):", Inlet_pressure)
'''



# Here we can vary parameters such as SA pitch size, vasoconstriction (affecting the lumen area) to see how it affects the flow rate
# we found a normal range for pitch size: [31-194] um
# Uterine contration can cause pitch size decrease. here we test how lower pitch size can affect total flow loss
Pitch_value=[]
flow_loss = []
for pitch in range(190,500,5):
    params.p = pitch*10**-3
    print("pitch, P*=, Rh*=", pitch, params.p/params.vessels['radius'][-1], 2*params.Rh/(2*params.vessels['radius'][-1]))
    Pitch_value.append(pitch)
    #params.p_star = params.p/(2*params.vessels['radius'][-1])
    [SA_flow, SA_pressure] = funcs.Pressure_driven(Inlet_pressure,resistance,Lower_limit=0.001, upper_limit=60)
    flow_loss.append(2*params.vessels['number'][-1]*SA_flow*10**-3) # ml/s # multiplied by 2 because we have 2 uterine artery and so 2 set of 
plt.figure()
plt.xlabel('Pitch (um)')
plt.ylabel('flow loss (ml/s)') 
plt.title('Flow loss through all SAs vs pitch size of the SAs')      
plt.plot(Pitch_value,flow_loss)
plt.show()
params.p = 400e-3 # mm back to average value

Vessel_Radius=[]
flow_loss = []
for radius in range(10,300,5):
    Vessel_Radius.append(radius)
    params.vessels['radius'][-1] = radius*10**-3
    print("radius, radius, pitch, P*=, Rh*=", radius, params.p, params.p/params.vessels['radius'][-1], 2*params.Rh/(2*params.vessels['radius'][-1]))
    [SA_flow, SA_pressure] = funcs.Pressure_driven(Inlet_pressure,resistance, Lower_limit=0.00001, upper_limit=150)
    flow_loss.append(params.vessels['number'][-1]*SA_flow*10**-3) # ml/s
plt.figure()
plt.xlabel('radius (um)')
plt.ylabel('flow loss (ml/s)') 
plt.title('Flow loss through all SAs vs SAs radius')      
plt.plot(Vessel_Radius,flow_loss)
plt.show()
params.vessels['radius'][-1] = params.vessels_bl['radius'][-1] # mm back to average value

flow_loss_3days = [element * 3*24*60*60 for element in flow_loss[0:9]]   # total blood loss after 3 days (changed into total sec)
fig, (ax1,ax2) = plt.subplots(2,1,sharex=True) #, figsize=(5,6))
ax1.spines['bottom'].set_visible(False)
ax1.tick_params(axis='x',which='both',bottom=False)
ax2.spines['top'].set_visible(False)
bs = 100
ts = 400
ax2.set_ylim(0,bs)
ax1.set_ylim(ts,1010)
ax1.set_yticks(np.arange(400,1011,100))
Vessel_r_strings = [str(item) for item in Vessel_Radius[0:9]]
bars1 = ax1.bar(Vessel_r_strings,flow_loss_3days)
bars2 = ax2.bar(Vessel_r_strings,flow_loss_3days)
# hide the spines between ax and ax2
ax1.spines.bottom.set_visible(False)
ax2.spines.top.set_visible(False)
ax1.xaxis.tick_top()
ax1.tick_params(labeltop=False)  # don't put tick labels at the top
ax2.xaxis.tick_bottom()
# Now, let's turn towards the cut-out slanted lines.
# We create line objects in axes coordinates, in which (0,0), (0,1),
# (1,0), and (1,1) are the four corners of the Axes.
# The slanted lines themselves are markers at those locations, such that the
# lines keep their angle and position, independent of the Axes size or scale
# Finally, we need to disable clipping.
d = .5  # proportion of vertical to horizontal extent of the slanted line
kwargs = dict(marker=[(-1, -d), (1, d)], markersize=12,
              linestyle="none", color='k', mec='k', mew=1, clip_on=False)
ax1.plot([0, 1], [0, 0], transform=ax1.transAxes, **kwargs)
ax2.plot([0, 1], [1, 1], transform=ax2.transAxes, **kwargs)
# Add a horizontal line at y=0.5
plt.axhline(y=80, color='r', linestyle='--', linewidth=2, label='Threshold')
plt.xlabel('radius (um)')
plt.ylabel('flow loss after 3 days (ml)') 
#plt.bar(Vessel_Radius[0:4],flow_loss_3days)
plt.show()


Vessel_length=[]
flow_loss = []
for length in range(1,10):
    Vessel_length.append(length)
    params.vessels['length'][-1] = length
    [SA_flow, SA_pressure] = funcs.Pressure_driven(Inlet_pressure,resistance, Lower_limit=0.00001, upper_limit=100)
    flow_loss.append(params.vessels['number'][-1]*SA_flow*10**-3) # ml/s
plt.figure()
plt.xlabel('length (mm)')
plt.ylabel('flow loss (ml/s)') 
plt.title('Flow loss through all SAs vs SAs length')      
plt.plot(Vessel_length,flow_loss)
plt.show()
params.vessels['length'][-1] = params.vessels_bl['length'][-1]


fig = plt.figure()
ax = ax = plt.axes(projection='3d')
for radius in range(10,15):
    Vessel_Radius=[]
    Vessel_length = []
    flow_loss = []
    for length in range(1,10):  # Endometrium thickness and so the SA length decreases as the layer sheds (goes down to 1mm after menstruation)
        Vessel_Radius.append(radius)
        Vessel_length.append(length)
        params.vessels['radius'][-1] = radius*10**-3
        params.vessels['length'][-1] = length
        [SA_flow, SA_pressure] = funcs.Pressure_driven(Inlet_pressure,resistance, Lower_limit=0.00001, upper_limit=50)
        flow_loss.append(params.vessels['number'][-1]*SA_flow*10**-3) # ml/s 
        plt.plot(np.array(Vessel_Radius), np.array(Vessel_length), np.array(flow_loss), color='green')
ax.set_title('Flow loss through all SAs')
ax.set_xlabel('radius (um)')
ax.set_ylabel('length (mm)')
ax.set_zlabel('flow loss (ml/s)', labelpad=10)
ax.view_init(elev=45, azim=135, roll=0) # Example: 30 degrees elevation, 45 degrees azimuth
ax.set_box_aspect(None, zoom=0.75)
plt.show()
params.vessels['radius'][-1] = params.vessels_bl['radius'][-1] # mm back to average value
params.vessels['length'][-1] = params.vessels_bl['length'][-1] # mm back to average value


fig = plt.figure()
ax = plt.axes(projection='3d')
for radius in range(10,15):
    Vessel_Radius=[]
    Vessel_length = []
    flow_loss_3Days = []
    for length in range(1,10):  # Endometrium thickness and so the SA length decreases as the layer sheds (goes down to 1mm after menstruation)
        Vessel_Radius.append(radius)
        Vessel_length.append(length)
        params.vessels['radius'][-1] = radius*10**-3
        params.vessels['length'][-1] = length
        [SA_flow, SA_pressure] = funcs.Pressure_driven(Inlet_pressure,resistance, Lower_limit=0.00001, upper_limit=50)
        flow_loss_3Days.append(params.vessels['number'][-1]*SA_flow*10**-3*3*24*60*60)
        plt.plot(np.array(Vessel_Radius), np.array(Vessel_length), np.array(flow_loss_3Days), color='green')
ax.plot((10, 14), (1,1), (80, 80), color='r', linestyle='dashed')
ax.set_title('Flow loss after 3 Days')
ax.set_xlabel('radius (um)')
ax.set_ylabel('length (mm)')
ax.set_zlabel('flow loss after 3 days (ml)')
ax.view_init(elev=45, azim=135, roll=0) # Example: 30 degrees elevation, 45 degrees azimuth
ax.set_box_aspect(None, zoom=0.85)
plt.show()
params.vessels['radius'][-1] = params.vessels_bl['radius'][-1] # mm back to average value
params.vessels['length'][-1] = params.vessels_bl['length'][-1] # mm back to average value
'''
## Calculate characteristic admittance,wave propogation constant, and uterine artery compliance
[CharacteristicAdmittance,WaveProp,UtCompliance]=funcs.characteristic_admittance(params.vessels,params.SA_IVS)
#Calculate effective admittance and reflection coefficient for each vessel
[EffectiveAdmittance,ReflectionCoefficients]=funcs.effective_admittance(params.vessels,params.SA_IVS,CharacteristicAdmittance,WaveProp,VenousResistance)

#Calculate phase and amplitude offset for waveform at insonation site vessel
#Output is [[amplitude],[phase]]
reflect_coeff=np.transpose(np.column_stack((np.absolute(ReflectionCoefficients[0][:]),np.angle(ReflectionCoefficients[0][:]))))
char_admit=np.transpose(np.column_stack((np.absolute(CharacteristicAdmittance[0][:]),np.angle(CharacteristicAdmittance[0][:]))))

#Real and imaginary parts of wave propogation constant
wave_prop_constant=np.transpose(np.column_stack((WaveProp[0][:].real,WaveProp[0][:].imag)))

## Incident flow profile, insonation site flow (incident, reflected, total), insonation site pressure, insonation site velocity
[InsonationSiteVelocity,time]=funcs.timecourse(params.StartTime,params.EndTime,params.dt,reflect_coeff,char_admit,wave_prop_constant,SteadyFlow,UtCompliance,'Uterine')



#Output to screen key properties of the flow velocity waveform    
funcs.flow_velocity_properties(InsonationSiteVelocity)    
#If selected as an option in VesselDefinition.py, plot flow velocity waveform
if(params.plotv=="y"): 
    plt.xlabel('time (seconds)')
    plt.ylabel('velocity (cm/s)') 
    plt.title('Uterine artery flow velocity waveform')      
    plt.plot(time,InsonationSiteVelocity)
    plt.show()
'''
    
    