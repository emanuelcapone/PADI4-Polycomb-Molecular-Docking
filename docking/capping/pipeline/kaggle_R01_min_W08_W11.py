# %% [markdown]
# Notebook Kaggle: RING1 wild type minimizzato, finestre W08-W11.
# Caricare insieme questo file e kaggle_vina_pipeline.py nel notebook Kaggle.

# %%
import os, runpy
os.environ["KAGGLE_TARGET_SYSTEM"] = "01_RING1wt_min"
runpy.run_path("/kaggle/input/capping-pipeline/kaggle_vina_pipeline.py", run_name="__main__")
