"""One yardstick for five wars: money per fighter and year from war against money offered by peace. Published figures only."""
from itertools import combinations
aceh=[230,10,36,682,77,70];mem=[323,2365,1331,826,472,89,86,25]
g=sum(aceh)*12e6/8577;m=sum(mem);print('Aceh recorded taxes, dollars a year',round(g),'members',m,'per member',round(g/m),'ten times',round(10*g/m))
inc=dict(protection=541,storage=953,base=886,labs=2621,airstrips=7154,sales=7000,kidnap=88560,extortion=1569,banks=2780,cattle=52668,fuel=42000)
exp=dict(arms=20000,uniforms=14000,explosives=4256,medical=1450,vehicles=1500,radio=8311,petrol=12515,personnel=5110,prisoners=7000,families=1773,abroad=476,captives=2382,social=327,internet=20,stations=431)
F=16672;food=6798*365*F/1e6;I=sum(inc.values());E=sum(exp.values())
print('FARC 2003, million pesos: income',I,'expenses without chemicals',E,'food',round(food),'chemicals up to',305000)
net=(I-E-food);print('net without chemicals',round(net),'per fighter, dollars',round(net*1e6/2359/F),'with chemicals',round((net-305000)*1e6/2359/F))
print('income before costs per fighter',round(I*1e6/2359/F),'; Colombia peace, dollars a year',240*12)
print('Angola a year, million dollars',round(3700/6.5),'; Sierra Leone per fighter',round(25e6/24352),round(125e6/24352),'; Mozambique party fund per fighter',15e6/20000)
print('chance that a random order puts the two broken agreements on top: 1 in',len(list(combinations(range(5),2))))
