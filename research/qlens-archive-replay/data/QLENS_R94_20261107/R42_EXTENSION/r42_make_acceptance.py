import csv, json
from pathlib import Path
root=Path('/mnt/data/qlens_r42_work')
src=root/'prior/R41_EXTENSION/R41_ACCEPTANCE_MATRIX.csv'
with src.open(newline='') as f: prev=list(csv.DictReader(f))
assert len(prev)==40
r42={
 'P04':'R42 29 individually driven 3-component vector DDA discrete responses computed, but continuum outgoing Maxwell field uncertified',
 'P05':'R42 exact per-mode weighted Parseval certificate plus 29 vector DDA solves; no actual continuous vector residual data yet',
 'P09':'R42 780-nm naive direct 3D-grid memory cost quantified; not an optical lens solution',
 'P10':'R42 780-nm full-wave continuum solve still missing; cannot reuse 30-GHz mesh',
 'P13':'R42 electron inventory/conditional atomic H first-ionization source energy computed; missing full cryogenic heat pathways',
 'F01':'R42 serial versus double-buffered 30Hz throughput and latency rigorously separated (24ms runtime illustrative only)',
 'O10':'R42 4ms/33.3333ms distinct temporal windows confirmed',
}
for row in prev: row['R42_update']=r42.get(row['ID'],'R41 judgment preserved; no new measurement or mathematical change')
additional=[
 ('R42P14','30-GHz plasma','Azimuthal full-vector Maxwell VIE commutation and Parseval residual aggregation','MATHEMATICAL_CLOSED','Identity eta_global^2=sum eta_m^2; proved for axisymmetric passive media, no computed full vector residual', 'R42'),
 ('R42P15','30-GHz plasma','Uniform weighted continuum residual budget for 29 blocks','CONDITIONAL_MODEL_CLOSED','eta_m<=1e-5/sqrt(29) V/m sufficient; each eta_m requires independent outgoing solution + certified quadrature','R42'),
 ('R42P16','30-GHz plasma','29-harmonic scalar finite-box multiscattering reference test','NUMERICAL_SURROGATE_ONLY','Computed for m=0..14 and ±m, not vector Maxwell; significant grid/box dependence; zero vector certification','R42'),
 ('R42P17','Cryogenics','Plasma electron inventory and conditional H ionization source-energy ledger','CONDITIONAL_ACCOUNTING_CLOSED','Hydrogen neutral assumption and replenishment interval are illustrative; physical plasma source and cryostage thermal coupling unspecified','R42'),
 ('R42P18','780-nm plasma','Uniform-grid memory/resource necessary for selected direct scheme','RESOURCE_ESTIMATE_CLOSED','1.01 PB for 10 samples/lambda Cartesian E-only grid; not a universal memory lower bound','R42'),
 ('R42P19','30-GHz plasma','Twenty-nine individually driven 3-component vector DDA outgoing discrete responses','DISCRETE_NUMERICAL_CLOSED','29 GMRES discrete vector systems solved with exact free-space off-site dipole Green; self-cell approximate and continuum residual NOT CLOSED','R42'),
 ('R42F05','30fps','Sequential acquisition+computation throughput versus independent pipelining','SCHEDULING_MODEL_CLOSED','24ms processing example is not measured WCET; 30fps only conditional on overlap, buffering and clock/queue proof','R42'),
]
for ID,scope,claim,status,issue,source in additional:
 prev.append(dict(ID=ID,scope=scope,claim=claim,prehardware_status=status,exact_unfilled_interface=issue,source=source,R42_update='New R42 calculation/proof; see technical supplement'))
out=root/'R42_ACCEPTANCE_MATRIX.csv'
with out.open('w',newline='') as f:
 writer=csv.DictWriter(f,fieldnames=list(prev[0]));writer.writeheader();writer.writerows(prev)
print('total',len(prev))
summary={'previous_rows':40,'new_R42_rows':7,'total_rows':len(prev),'new_exact_closed_mathematical_interfaces': ['full vector modal Parseval and per-mode residual norm aggregation','conditional electron inventories and energy accounting','serial vs pipeline 30fps schedule'],
 'numerical_advance_not_vector_maxwell': '29 scalar finite-box surrogate responses PLUS 29 separately driven vector dipole responses; continuum not certified',
 'remaining_preexperiment_computations':['29 continuum-certified full-vector outgoing 30GHz Maxwell fields (29 discrete DDA responses now calculated)','continuous VIE residual per m at full accuracy','full 780nm optical plasma vector Maxwell wavefront/transmission','full quantified optical 4-mode transfer, missing mode and noise','definite cryogenic/source and sensor device parameter fixtures','actual integrated 30fps WCET on chosen hardware'],
 'hardware_only':['actual plasma, cryogenic, optical device operation','real astronomy/magnetic/gravity images','30fps real raw acquisition'],
 'no_standard_physics_detection_claim':['additional dimensions','new forces','dark matter species uniqueness']}
(root/'R42_ACCEPTANCE_SUMMARY.json').write_text(json.dumps(summary,indent=2)+'\n')
