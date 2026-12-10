# FragMCTS: Fragment-Constrained LLM Sampling Guided by MCTS for Multi-Objective Molecule Generation

<p align="center">
  <a href="https://ojs.aaai.org/index.php/AAAI/article/view"><img src=https://img.shields.io/badge/AAAI-2027-blue alt="AAAI 2027"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-green.svg" alt="License"></a>
</p>

**FragMCTS** is a fragment-based multi-objective molecule generation framework that couples Pareto-aware Monte Carlo Tree Search with LLM-based molecular sampling.

For full methodological details, please refer to the paper:
> **FragMCTS: Fragment-Constrained LLM Sampling Guided by MCTS for Multi-Objective Molecule Generation**
> Hao Tuo, Xuanning Hu, Xueyan Liu, Bo Yang.
> *AAAI 2027* · [Paper Link]


<p align="center">
  <img src="Fig1_new.png" alt="FragMCTS Overview" width="50%">
</p>

<p align="center">
  <img src="Fig2_new_1.png" alt="FragMCTS Overview" width="100%">
</p>
---

## News

| Date | Update |
|------|--------|
| 2026-12 | Code released on GitHub |
| 2026-12 | FragMCTS accepted at **AAAI 2027** |

---

## 1. Environment Setup



```
conda env create --name MCTS_MO --file=environment.yml
conda activate MCTS_MO
```

---

## 2. Prepare the reward function

Save your multi reward functions in one python file in ~/reward/



## 3. Prepare the config 

Fill the plantform_url , api_key, model_engine, temperature with your LLM API plantform settings;
Fill the n_jobs with the numbers of your objections;
File the reward.module with your reward function script name.


## 4. Run
```
python run.py --config #your config file# --output-dir #exp dir# 
```


