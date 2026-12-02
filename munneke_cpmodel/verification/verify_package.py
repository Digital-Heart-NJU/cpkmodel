"""Compare an independent run with the archived full heartbeat and record numerical differences."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from cpmodel.runtime import configure
configure()
import argparse
import json
import numpy as np
from cpmodel.model import read,write,sha
from cpmodel.kernel import VOLUME_COLUMNS

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--run-folder',default='runs/export_smoke')
    parser.add_argument('--record',default='verification/export_verification.json')
    args=parser.parse_args();folder=Path(args.run_folder)
    if not folder.is_absolute():folder=ROOT/folder
    summary=read(folder/'summary.json')
    with np.load(ROOT/'verification/reference_heartbeat.npz',allow_pickle=False) as ref,np.load(folder/'trajectory.npz',allow_pickle=False) as run:
        np.testing.assert_allclose(run['absolute_time'],ref['absolute_time'],atol=1e-10,rtol=0)
        np.testing.assert_allclose(run['state'],ref['state'],atol=1e-9,rtol=1e-10)
        np.testing.assert_allclose(run['obs'],ref['obs'],atol=1e-6,rtol=1e-10)
        dv=run['state'][:,VOLUME_COLUMNS]-ref['state'][:,VOLUME_COLUMNS];dv[:,:4]*=1e6
        po=np.r_[0:4,10:15,24:35,61];qo=np.r_[4:10,35:48]
        errors=dict(volume_max_ml=float(abs(dv).max()),pressure_max_mmhg=float(abs(run['obs'][:,po]-ref['obs'][:,po]).max()),
                    flow_max_ml_s=float(abs(run['obs'][:,qo]-ref['obs'][:,qo]).max()))
    result=dict(passed=True,full_heartbeat_duration_s=.85,reference_state_and_observation_match=True,
        error=errors,conservation={key:summary[key] for key in ('max_blood_drift_ml','max_partition_integral_error_ml','max_instant_mass_error_ml_s','max_port_pressure_error_mmhg')},
        runtime_external_research_directory_required=False,clinical_healthy_baseline=False,
        reference_sha256=sha(ROOT/'verification/reference_heartbeat.npz'),parameter_sha256=summary['parameter_sha256'])
    record=Path(args.record)
    if not record.is_absolute():record=ROOT/record
    write(record,result);print(json.dumps(result,ensure_ascii=False,indent=2))

if __name__=='__main__':main()
