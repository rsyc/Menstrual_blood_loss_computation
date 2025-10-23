#!/usr/bin/python
import numpy as np
import VesselDefinition as params
import sympy
from sympy import symbols, Eq, solve
from decimal import Decimal, getcontext, ROUND_HALF_UP
from scipy.optimize import root_scalar

# Set global precision for decimal operations
getcontext().prec = 4  # Set precision to 4 significant digits

##Function definitions: contains all the routines required to calculate admittance, sum through a network structure, apply boundary conditions and export solutions.
def total_resistance(vessels,terminals):
    #Calculates total resistance of the uterine arteries, outputs this resistance and a venous equivalent resistance (half of arterial resistance)
    resistance=np.zeros(np.size(vessels))
    total_resistance=0.0
    
    for i in range(0,np.size(vessels)):
        #Poiseille resistance of each vessels
        if params.viscosity_correction:
            nu0 = 1.2e-3 # plasma viscosity
            mu = mu_rel(params.vessels['radius'][i], nu0)
        else:
            mu = params.mu
        resistance[i]=8.0*mu*vessels['length'][i]/(np.pi* vessels['radius'][i]**4.0)/vessels['number'][i] # Poiseuille resistance
        #81.0*params.mu*vessels['length'][i]/(8.0*np.pi* vessels['radius'][i]**4.0)/vessels['number'][i]  # from Alys's paper
        if(vessels['vessel_type'][i]=='Anastomose'):
            anast_index=i
            Resistance_noSA = total_resistance
        elif (vessels['vessel_type'][i]=='Radial'):
            Resistance_noSA = total_resistance+resistance[i]
            total_resistance=total_resistance+resistance[i]
        else:
            total_resistance=total_resistance+resistance[i]

    '''if(vessels['length'][anast_index]==0.0):
        venous_resistance=0.0
        #Only IVS contribution to resistance (as in Mo et al. A transmission line modelling approach to the interpretation of uterine doppler waveforms. Ultrasound in Medicine and Biology, 1988. 14(5): p. 365-376.)
        parallel_resistance=terminals[2]*terminals[0]
    else:        
        venous_resistance=Resistance_noSA/2.0 #Assuming veins are half as resistive as arteries
        #add terminal and anastomosis resistance in parallel
        parallel_resistance=1.0/(1.0/(resistance[anast_index]+venous_resistance)+terminals[2]*1.0/terminals[0])'''
        
    #total_resistance=total_resistance+parallel_resistance
    return [total_resistance,resistance, Resistance_noSA]

def Flow_driven(inlet_flow,resistance, Resistance_noSA):
    n = params.vessels['length'][-1]/params.p #5.0 # number of turns
    Rh_star = params.Rh/(2*params.vessels['radius'][-1])#
    p_star = params.p/(2*params.vessels['radius'][-1]) 
    L = n*((2*np.pi*params.Rh)**2 + params.p**2)# Uncoiled_length
    
    if params.viscosity_correction:
        nu0 = 1.2e-3 # plasma viscosity
        mu = mu_rel(params.vessels['radius'][-1], nu0)
    else:
        mu = params.mu
    
    SA_flow= inlet_flow/params.vessels['number'][-1]
    Re =  params.rho*SA_flow*2*params.vessels['radius'][-1]/(mu*np.pi*params.vessels['radius'][-1]**2)  # Reynolds number
    print("Reynold number at SA flow driven: ", Re )
    # the formulae for the friction factor for helical/spiral shapes is extracted from Omran's paper: https://www.sciencedirect.com/science/article/abs/pii/S0009250919305822
    D = (Rh_star**params.p6*(1+(p_star/(2*np.pi*Rh_star))**2))**(-params.p7)
    A = params.p1*D*(D/Re)**params.p2
    B = (Rh_star+1/Rh_star)**params.p3
    C = params.p4*D*p_star*Rh_star**(-params.p5)
    fc = 64/Re + A*B*np.exp(-C)
    p3 = params.p_vanus + fc*L*params.rho*SA_flow**2/(4*np.pi**2*params.vessels['radius'][-1]**5)
    print("SA resistance:", fc*L*params.rho*SA_flow**2/(4*np.pi**2*params.vessels['radius'][-1]**5))
    Inlet_pressure = p3 + inlet_flow*(Resistance_noSA)
    
    #print(solution)
    return [Inlet_pressure, p3]

def Pressure_driven(Inlet_Pressure,resistance,Lower_limit, upper_limit):
    
    n = params.vessels['length'][-1]/params.p #5.0 # number of turns
    Rh_star = params.Rh/(2*params.vessels['radius'][-1])#
    p_star = params.p/(2*params.vessels['radius'][-1]) 
    L = n*((2*np.pi*params.Rh)**2 + params.p**2)# Uncoiled_length
    
    symbol_names = [f'pressure{i}' for i in range(np.size(params.vessels)+1)]
    symbol_names.append('Q')
    syms = list(symbols(' '.join(symbol_names)))
    for i in range(1,np.size(params.vessels)):
        syms[i] = syms[i-1] - params.vessels['number'][-1]*syms[-1]*resistance[i-1]
        #print(syms[i],'resistance at that level:', resistance[i-1])
        if i==1:
            syms[i] = syms[i].subs(syms[0], Inlet_Pressure)
            #print('First equ',syms[i],'resistance at that level:',resistance[i-1])
    eq1 = syms[i] 
    #eq1 = Eq(symbols(symbol_names[i])-syms[i],0)
    if params.viscosity_correction:
        nu0 = 1.2e-3 # plasma viscosity
        mu = mu_rel(params.vessels['radius'][i], nu0)
    else:
        mu = params.mu
    Re =  params.rho*syms[-1]*2*params.vessels['radius'][i]/(mu*np.pi*params.vessels['radius'][i]**2)  # Reynolds number
    # the formulae for the friction factor for helical/spiral shapes is extracted from Omran's paper: https://www.sciencedirect.com/science/article/abs/pii/S0009250919305822
    D = (Rh_star**params.p6*(1+(p_star/(2*np.pi*Rh_star))**2))**(-params.p7)
    A = params.p1*D*(D/Re)**params.p2
    B = (Rh_star+1/Rh_star)**params.p3
    C = params.p4*D*p_star*Rh_star**(-params.p5)
    fc = 64/Re + A*B*np.exp(-C)# friction factorfor spiral arteries considering pitch size
    eq2 = Eq(symbols(symbol_names[i])-fc*L*params.rho*syms[-1]**2/(4*np.pi**2*params.vessels['radius'][i]**5),0)
    
    #print(eq1)
    #print(eq2)
    equation = syms[i]-fc*L*params.rho*syms[-1]**2/(4*np.pi**2*params.vessels['radius'][i]**5)
    #solution = sympy.solveset(equation, syms[-1], domain=sympy.Reals)
    #solve(syms[i]-fc*L*params.rho*syms[-1]**2/(4*np.pi**2*params.vessels['radius'][i]**5), syms[-1], simplify=True, rational=False)
    # Convert the symbolic equation to a numerical function
    func_num = sympy.lambdify(syms[-1], equation, 'numpy')
    
    # Use SciPy's numerical solver
    solution = root_scalar(func_num, bracket=[Lower_limit, upper_limit])
    #print(solution)
    SA_flow = solution.root
    SA_pressure = eq1.subs(syms[-1], solution.root)
    print("Reynold number at SA pressure driven: ", Re.subs(syms[-1], solution.root) )
    
    return [SA_flow, SA_pressure]

def mu_rel(vessel_radius, nu0):
    # the computation of viscosity is done based on the paper: "Blood viscosity in microvessels: Experiment and theory" by "Timothy W. Secomb, Axel R. Pries"
    H_D = 0.45 # discharge hematocrit
    D = 2.0*vessel_radius*1e3 # vessel diameter in um
    #C = (0.8+np.exp(-0.075*D))*(-1+(1+10**(-11)*D**12)**(-1)) + (1+10**(-11)*D**(12))**(-1)
    mu_45 = 6*np.exp(-0.085*D) + 3.2 - 2.44*np.exp(-0.06*D**(0.645))
    viscosity = nu0*(1 + (mu_45-1)*(D/(D-1.1))**2 )*(D/(D-1.1))**2 #nu0*(1 + (mu_45-1) * ((1-H_D)**C-1)/((1-0.45)**C-1) * (D/(D-1.1))**2 )*(D/(D-1.1))**2
    return viscosity    

def characteristic_admittance(vessels,terminals):
    #Calculates characteristic admittance of each blood vessel following the model employed by Mo et al. A transmission line modelling approach to the interpretation of uterine doppler waveforms. Ultrasound in Medicine and Biology, 1988. 14(5): p. 365-376. Outputs characteristic admittance, propagation constant and uterine artery compliance
    #initialise admitance and propogation constant
    char_admit=np.zeros((np.size(vessels),params.NHar),dtype=complex)
    prop_const=np.zeros((np.size(vessels),params.NHar),dtype=complex)
    C=np.zeros(np.size(vessels))
    L=np.zeros(np.size(vessels))
    R=np.zeros(np.size(vessels))
    G=np.zeros(np.size(vessels))
    for i in range(0,np.size(vessels)):
        hbar=params.h*vessels['radius'][i]
        C[i]=3.0*np.pi*vessels['radius'][i]**3/(2.0*hbar*params.E)# Compliance per unit length
        L[i]=9.0*params.rho/(4.0*np.pi*vessels['radius'][i]**2)#inertia term per unit length
        R[i]=81.0*params.mu/(8.0*np.pi*vessels['radius'][i]**4) #laminar resistance per unit length
        G[i]=0.0
        for j in range(0,params.NHar):
            omega=(j+1)*2.0*np.pi*params.HeartRate/60.0
            char_admit[i][j]=np.sqrt(G[i]+complex(0.0,1.0)*omega*C[i])/np.sqrt(R[i]+complex(0.0,1.0)*omega*L[i])*vessels['number'][i] #summed in parallel
            prop_const[i][j]=np.sqrt((G[i]+complex(0.0,1.0)*omega*C[i])*(R[i]+complex(0.0,1.0)*omega*L[i]))
            
    utcomp=C[0]
    return [char_admit,prop_const,utcomp]
    
def effective_admittance(vessels,terminals,char_admit,prop_const,v_resist):
    #Calculates effective  admittance and reflection coefficient of each of each blood vessel. Outputs are effective admittance and reflection coefficient
    #initialise effective admittance and reflection coefficiet
    eff_admit=np.zeros((np.size(vessels),params.NHar),dtype=complex)
    reflect=np.zeros((np.size(vessels),params.NHar),dtype=complex)
    #First consider the terminal admitance, which is the admittance of the asastomoses and veins (in series) added in parallel to the SA/IVS admittance
    for i in range(0,np.size(vessels)):
        if(vessels['vessel_type'][i]=='Anastomose'):
            for j in range(0,params.NHar):
                eff_admit[i][j]=char_admit[i][j]/(1.0+char_admit[i][j]*v_resist) #adding venous resistance in series
            for j in range(0,params.NHar):
                omega=(j+1)*2.0*np.pi*params.HeartRate/60.0
                IVS_admit=terminals[2]*(1.0+complex(0.0,1.0)*omega*terminals[0]*terminals[1])/terminals[0]
                eff_admit[i][j]=eff_admit[i][j]+IVS_admit
                
    #Step backward through network and calculate effecitive admittances 
    for i in range(np.size(vessels)-2,-1,-1):
        daughter_admit=eff_admit[i+1][:]
        reflect[i][:]=np.divide(char_admit[i][:]-daughter_admit,char_admit[i][:]+daughter_admit)
        eff_admit[i][:]=char_admit[i][:]*(1.0-reflect[i][:]*np.exp(-2.0*prop_const[i][:]*vessels['length'][i]))\
            /(1.0+reflect[i][:]*np.exp(-2.0*prop_const[i][:]*vessels['length'][i]))
    
    return [eff_admit,reflect]
    
def flow_velocity_properties(velocity):
    #Outputs properties of the velocity waveform
    print("Velocity waveform properties ")
    print("=============================")
    print('S/D = ' + str(np.max(velocity)/np.min(velocity)))
    print('RI = ' + str((np.max(velocity)-np.min(velocity))/np.max(velocity)))
    print('PI = ' + str((np.max(velocity)-np.min(velocity))*np.size(velocity)/np.sum(velocity)))
    
    #check for notch - note that this is a simple assessment of the characteristics of the waveform and will fail fo some complicated waveforms but works for most physiologically realistic parameter sets. Plot your waveform if you are simulating something perturbed far from the phyisological range (especially with many reflections) to confirm accuracy of outputs.
    point1=1
    point2=1
    checksize=np.size(velocity)-2
    while(velocity[point1+1]>velocity[point1] and point1<checksize): #expect one monotonically increasing then decreasing waveform prior to notch
        point1=point1+1
    while(velocity[point1+1]<velocity[point1] and point1<checksize):
        point1=point1+1
    point2=point1
    while(velocity[point2+1]>velocity[point2] and point2<checksize):
        point2=point2+1
    if(point1 < point2):
        print("Notch present")
        print("Notch height " + str(velocity[point2]-velocity[point1]))
        print("Notch ratio "+ str((velocity[point2]-velocity[point1])/(np.max(velocity)-np.min(velocity))))
        
    else:
        print("No notch present")

        
def timecourse(StartTime,EndTime,dt,reflect_coeff,char_admit,wave_prop_constant,SteadyFlow,UtCompliance,vessel):
    #Convert admittance spectra to time dependent waveforms as described by Mo et al. A transmission line modelling approach to the interpretation of uterine doppler waveforms. Ultrasound in Medicine and Biology, 1988. 14(5): p. 365-376.) Output is insonation site velocity and time, for plotting but interested users can add outputs.
    print(vessel)
    for i in range(0, np.size(params.vessels)):
        if(params.vessels['vessel_type'][i]==vessel):
            vessel_index = i

    LengthOfUterine=params.vessels['length'][vessel_index] #mm
    UterineRadius=params.vessels['radius'][vessel_index]#mm
    if(vessel == 'Uterine'):
        assemssment_point = params.Dist2Inson

    #define time coursr
    NTime=int(np.ceil((EndTime-StartTime)/dt))
    time=np.zeros(NTime)
    IncidentFlow=np.zeros(NTime)
    #initialise waveforms
    InsonationIncidentFlow=np.zeros(NTime) #ml/min
    InsonationReflectFlow=np.zeros(NTime) #ml/min
    InsonationSitePressureIn=np.zeros(NTime) #Pa
    InsonationSitePressureRef=np.zeros(NTime) #Pa
    InsonationSitePressure=np.zeros(NTime) #Pa
    InsonationSiteVelocity=np.zeros(NTime) #cm/s
    InsonationSiteTotalFlow=np.zeros(NTime)
    for i in range(0,NTime):
        time[i]=dt*i
        for j in range(0,params.NHar):

            IncidentFlow[i]=IncidentFlow[i]+params.IWavHar[1,j]*np.cos(2*np.pi*time[i]*params.IWavHar[0,j]+params.IWavHar[2,j])
        
            InsonationIncidentFlow[i]=InsonationIncidentFlow[i]+\
            params.IWavHar[1,j]*np.exp(-assemssment_point*wave_prop_constant[0,j])*\
            np.cos(2*np.pi*time[i]*params.IWavHar[0,j]+params.IWavHar[2,j]-wave_prop_constant[1,j]*assemssment_point)
        
            InsonationReflectFlow[i]=InsonationReflectFlow[i]-\
            reflect_coeff[0,j]*params.IWavHar[1,j]*np.exp((-assemssment_point-LengthOfUterine)*wave_prop_constant[0,j])*\
            np.cos(2*np.pi*time[i]*params.IWavHar[0,j]+params.IWavHar[2,j]-wave_prop_constant[1,j]*(assemssment_point+LengthOfUterine)+reflect_coeff[1,j])
        
            #Incident pressure is characteristic impedance times incident flow
            InsonationSitePressureIn[i]=InsonationSitePressureIn[i]+\
            params.IWavHar[1,j]*np.exp(-assemssment_point*wave_prop_constant[0,j])*1000.0/60.0*np.cos(2*np.pi*time[i]*params.IWavHar[0,j]+params.IWavHar[2,j]-wave_prop_constant[1,j]*assemssment_point-char_admit[1,j])/char_admit[0,j]
        
            #Reflected pressure is characteristic impedance times reflcted flow
            InsonationSitePressureRef[i]=InsonationSitePressureRef[i]-\
            reflect_coeff[0,j]*params.IWavHar[1,j]*np.exp((-assemssment_point-LengthOfUterine)*wave_prop_constant[0,j])*1000.0/60.0*\
            np.cos(2*np.pi*time[i]*params.IWavHar[0,j]+params.IWavHar[2,j]-wave_prop_constant[1,j]*(assemssment_point+LengthOfUterine)+reflect_coeff[1,j]-char_admit[1,j])/char_admit[0,j]
        
                
            InsonationSitePressure[i]=InsonationSitePressureIn[i]+InsonationSitePressureRef[i]+80*133   
            InsonationSiteTotalFlow[i]= InsonationIncidentFlow[i]+InsonationReflectFlow[i]+SteadyFlow
            InsonationSiteVelocity[i]=(InsonationSiteTotalFlow[i])*(1000.0/60.0)/(np.pi*UterineRadius*UterineRadius+UtCompliance*(InsonationSitePressure[i]))/10.0
    
    return [InsonationSiteVelocity,time]