"""Recalculate the frozen numerical analyses and all analysis graphics."""
import os,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
STEPS=['70_detect_binned', '71_recompute', '78_four_doc', '79_preference_transition', '72_family_clean', '82_decomposition_sensitivity', '73_clean_chemotype', '74_model_clean', '75_clean_summary', '85_lead_sources', '86_overlap_audit', '76_figs_revision', '84_lead_optimization_figure', '88_expanded_figures', '89_graphical_abstract', 'verify_results']

if __name__=="__main__":
    env=dict(os.environ,PYTHONIOENCODING="utf-8",MPLBACKEND="Agg",PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([sys.executable,str(ROOT/"prepare_inputs.py")],cwd=ROOT,env=env,check=True)
    for directory in ("data/processed","figures","results"):
        (ROOT/directory).mkdir(parents=True,exist_ok=True)
    for name in STEPS:
        print("Running "+name,flush=True)
        subprocess.run([sys.executable,str(ROOT/"code"/(name+".py"))],cwd=ROOT,env=env,check=True)
