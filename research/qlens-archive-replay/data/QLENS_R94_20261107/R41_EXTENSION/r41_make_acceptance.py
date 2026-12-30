#!/usr/bin/env python3
"""Source-grounded prehardware scope/verification ledger. No invented empirical observations."""
import csv,json
from pathlib import Path
P=Path(__file__).resolve().parent
rows=[]
def add(ID,scope,claim,status,interface,prior):
    rows.append(dict(ID=ID,scope=scope,claim=claim,prehardware_status=status,exact_unfilled_interface=interface,source=prior))
# The core mathematical/physical claims and remaining interfaces in R28--R40.
add('O01','Glauber','28x4 passive transfer and 16 real first-order components','MODEL_CLOSED','As-built 28x4 Jones/transfer and noise covariance are unknown','R28')
add('O02','Glauber','Correct Gij/Cij transpose and normal ordering','MODEL_CLOSED','Instrument detector convention must be applied without swapping indices','R38,R39')
add('O03','Glauber','4-mode Maxwell Poynting image reconstruction','MODEL_CLOSED','Calibrate spatial modes and detector apertures; outside-mode energy remains unknown','R28,R31')
add('O04','Glauber','448 output fanout pixels are distinct 4-mode spatial degrees of freedom','FALSE_AS_STATED','448 pixels fan out 28 spot intensities; optical coherence rank at most 16','R28,R31')
add('O05','Glauber','Actual first-order correlation imaging at 30fps','HARDWARE_ONLY','Independent measured 30fps frames with timing, QE, calibration and confidence limits','R28,R31')
add('O06','Glauber','Unrestricted G2 recovered from R28 8 SPAD arms','NON_IDENTIFIABLE','Only gated click statistics guaranteed; unrestricted photon-number moments need extra data','R29,R30,R33')
add('O07','Glauber','Finite photon-number threshold click inversion','CONDITIONAL_MODEL_CLOSED','Bounded photon support and calibrated efficiencies must be accepted','R29,R30')
add('O08','Glauber','Unbounded photon-count G2 confidence interval','CONDITIONAL_MODEL_CLOSED','Require verified mu2 and mu3 tail/moment bounds, efficiency and preparation stability','R33')
add('O09','Glauber','8-SPAD and 12-SPAD data budget is unique','SPECIFICATION_AMBIGUITY','Two different detector fixtures/rates; freeze channel count and sample rate before one BOM','R28,R29,R30,R41')
add('O10','Glauber','4ms G1 exposure equals 33.3333ms G2 gate average','FALSE_AS_STATED','Distinct temporal estimands; label windows or assume and test stationarity','R28,R41')
add('O11','Glauber','Bilinear image uncertainty from field/coherence uncertainty','CONDITIONAL_MODEL_CLOSED','Calibrated field/covariance error intervals needed in instrument','R37,R38')
add('P01','30-GHz plasma','TE/TM m0 finite-cylinder discrete solutions','NUMERICAL_SUBMODEL_CLOSED','These m0 solutions cannot represent oblique y-polarized full incidence','R35,R36,R40')
add('P02','30-GHz plasma','27 input Maxwell harmonics and nominal tail criterion','CONDITIONAL_MODEL_CLOSED','Retained multiple-scattering fields and continuous VIE residual remain uncomputed','R40')
add('P03','30-GHz plasma','29-harmonic robust tail across designated geometry/material envelope','CONDITIONAL_MODEL_CLOSED','Required true weighted VIE residual <= 1e-5 V/m, still not computed','R41')
add('P04','30-GHz plasma','Finite-cylinder full vector multiscattering field for 29 m modes','COMPUTATION_NOT_CLOSED','Must compute exact outgoing all-m response, not Born or finite-box scalar algebraic residual','R39,R40,R41')
add('P05','30-GHz plasma','Verified continuum VIE residual over exact D','COMPUTATION_NOT_CLOSED','No continuous weighted-L2 or L-infinity residual enclosure of retained field exists','R38,R40,R41')
add('P06','30-GHz plasma','Exact transparent radiation condition','MODEL_INTERFACE_CLOSED','Finite-box absorbing boundary truncation must be certified separately or avoided via exact VIE','R38,R41')
add('P07','30-GHz plasma','Bulk passive Drude and finite boundary energy ledger','CONDITIONAL_MODEL_CLOSED','Plasma density/collision-rate and surface errors are not measured','R30,R34,R35')
add('P08','30-GHz plasma','RF far- and near-field error bar against 0.001 V and 0.01 V/m','CONDITIONAL_MODEL_CLOSED','Only holds if a verified retained continuum residual meets the acceptance norm','R38,R40,R41')
add('P09','780-nm plasma','Optical thin-lens paraxial phase and focal distance','APPROX_MODEL_CLOSED','Full finite-cylinder vector Maxwell solution and emission/absorption bounds missing','R32,R33')
add('P10','780-nm plasma','Finite optical-plasma vector full-wave performance','COMPUTATION_NOT_CLOSED','Certified 780nm material model with explicit cylindrical boundaries and outgoing residual needed','R34,R41')
add('P11','Cross-frequency','One dense plasma cell passes 30GHz AND strongly focuses 780nm','EXCLUDED_IN_SPECIFIED_MODEL','R34 cold-plasma density/dispersion transmission obstruction','R34')
add('P12','Cross-frequency','Separate RF and optical plasmas connected by common timing/calibration','INTERFACE_SPECIFIED','No RF->optical frequency conversion without separate tested converter','R32,R34,R41')
add('P13','Cryogenics','Cooling load and detector integration mathematical feasibility','PARAMETRIC_ONLY','Need as-built thermal load, cooler capacity, vibrations, temperature gradients and shielding','R32,R35')
add('S01','Astronomy','Inverse DFT for known seven-bin sky','CONDITIONAL_MODEL_CLOSED','Real baseline, wavelength, pointing, OPD, sky-model tail and visibility calibration unknown','R29,R30')
add('S02','Astronomy','Unrestricted continuous sky from seven-bin/4-input data','NON_IDENTIFIABLE','Finite Fourier measurements have exact nullspace','R30,R31')
add('S03','Magnetics','Vector B-field from calibrated full-rank sensors','CONDITIONAL_MODEL_CLOSED','Actual sensor gain, bandwidth, geometry, noise and coordinates unknown','R29,R35')
add('S04','Gravity','Acceleration from cold atom phase with branch resolution','CONDITIONAL_MODEL_CLOSED','Motion reference, phase unwrapping, scale, cycle time and gradiometer baseline needed','R29,R31')
add('S05','Gravity','Exterior gravimetry uniquely identifies hidden matter composition','NON_IDENTIFIABLE','Same exterior field can arise from distinct spherical mass densities','R30,R35')
add('S06','Fusion','Joint sensor block with rank and cross-talk guarantee','CONDITIONAL_MODEL_CLOSED','Empirical cross-talk bound and common calibration/motion/georeference needed','R35')
add('S07','Fusion','All channels observe identical time support per frame','FALSE_AS_STATED','G1 4ms, G2 33.3333ms, atom gravity slower: separate sampling windows and freshness','R28,R35,R41')
add('F01','30fps','30Hz display schedule under per-stage WCET <33.333ms','CONDITIONAL_MODEL_CLOSED','Measured WCET, jitter, queues, USB/PCIe bandwidth, display refresh and temperature','R28,R31,R35')
add('F02','30fps','Observed 30Hz new raw gravity signal using 0.7Hz sensor','NON_IDENTIFIABLE','30Hz display repeats/interpolates old gravity measurements','R35,R36')
add('F03','30fps','Synthetic 30fps video or test equals hardware demonstration','FALSE_AS_STATED','Instrument time-stamped acquisition and loss-free pipeline required','R31,R39')
add('F04','30fps','Unrestricted 30Hz G2 map over all 16,384 spatial pixels','NON_IDENTIFIABLE','Four ROI click gates do not measure each spatial pixel g2','R28,R31')
add('N01','Beyond standard','Observing additional dimensions','NO_VALIDATED_COUPLING','No accepted interaction and readout operator in established physics','R29,R35')
add('N02','Beyond standard','Observing two new forces','NO_VALIDATED_COUPLING','No accepted force model, sensor response, likelihood and independent discriminant','R29,R35')
add('N03','Beyond standard','Direct dark matter identification by standard gravity imagery','NON_IDENTIFIABLE','Gravitational inverse map cannot resolve material species from exterior field alone','R30,R35')
add('N04','Beyond standard','Unlimited new free energy generated by optics','EXCLUDED_BY_PASSIVE_ENERGY_BALANCE','Passive Maxwell Poynting ledger and input power conservation','R33,R35')
add('N05','Novelty','World-first actually operating combined quantum-energy-screen instrument','HARDWARE_AND_PRIOR_ART_ONLY','Dated as-built demonstration plus claim-specific publication/patent search','R28,R30')

assert len(rows)==40, len(rows)
fields=['ID','scope','claim','prehardware_status','exact_unfilled_interface','source']
with (P/'R41_ACCEPTANCE_MATRIX.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
from collections import Counter
summary={'total_unique_checks':len(rows),'status_counts':dict(Counter(r['prehardware_status'] for r in rows)), 'all_ids':[r['ID'] for r in rows],
         'scope':'R28-R40 prehardware mathematical and engineering audit; not empirical closure'}
(P/'R41_ACCEPTANCE_SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary['status_counts'],indent=2));print('total',len(rows))
