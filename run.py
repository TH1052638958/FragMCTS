import argparse
from logging import getLogger, StreamHandler, FileHandler, Formatter, INFO, DEBUG
from importlib import import_module
import os
import sys
import pandas as pd
sys.path.append(os.getcwd())
if "--debug" not in sys.argv:
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"  # Disable Tensorflow debugging information
import pickle
import re
import yaml

from numpy.random import default_rng
from rdkit import RDLogger



import chemtsv2
from chemtsv2.mcts import MCTS, State

from chemtsv2.preprocessing import smi_tokenizer, selfies_tokenizer_from_smiles


def get_parser():
    parser = argparse.ArgumentParser(
        description="", usage=f"python {os.path.basename(__file__)} -c CONFIG_FILE"
    )
    parser.add_argument(
        "-c",
        "--config",
        type=str,
        metavar="FILE",
        required=True,
        help="Path to a config file (e.g., config/setting.yaml).",
    )
    parser.add_argument(
        "--fragment",
        type=int,
        required=True,
        help="Seed SMILES; extend from the last atom (e.g., 'CCO' -> from O).",
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Enable debug logging",
    )
    parser.add_argument(
        "--gpu",
        type=str,
        metavar="IDX[,IDX...]",
        help="Use only these GPUs indices (e.g. 0,1). Omit to run on CPU only.",
    )
    parser.add_argument(
        "--use_gpu_only_reward",
        action="store_true",
        help="Run reward calculation on GPU only; others stay on CPU. Requires --gpu.",
    )
    parser.add_argument(
        "--input_smiles",
        type=str,
        metavar="SMILES",
        help="Seed SMILES; extend from the last atom (e.g., 'CCO' -> from O).",
    )
    parser.add_argument(
        "--output_dir",
        type=str,
        required=True,
        help="Seed SMILES; extend from the last atom (e.g., 'CCO' -> from O).",
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"{chemtsv2.__version__}"
    )
    return parser.parse_args()


def get_logger(level, save_dir):
    logger = getLogger(__name__)
    logger.setLevel(level)
    logger.propagate = False

    formatter = Formatter("%(asctime)s : %(levelname)s : %(message)s ")

    fh = FileHandler(filename=os.path.join(save_dir, "run.log"), mode="w")
    fh.setLevel(level)
    fh.setFormatter(formatter)
    sh = StreamHandler()
    sh.setLevel(level)
    sh.setFormatter(formatter)

    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def set_default_config(conf):
    conf.setdefault("c_val", 1.0)
    conf.setdefault("threshold_type", "generation_num")
    conf.setdefault("hours", 1)
    conf.setdefault("generation_num", 10000)
    conf.setdefault("simulation_num", 3)
    conf.setdefault("expansion_threshold", 0.995)
    conf.setdefault("flush_threshold", -1)
    conf.setdefault("infinite_loop_threshold_for_selection", 1000)
    conf.setdefault("infinite_loop_threshold_for_expansion", 20)
    conf.setdefault("fix_random_seed", False)
    conf.setdefault("random_seed", -1)

    #conf.setdefault("output_dir", "result_EGFR_MET_4")

    conf.setdefault("use_lipinski_filter", False)
    conf.setdefault(
        "lipinski_filter",
        {
            "module": "filter.lipinski_filter",
            "class": "LipinskiFilter",
            "type": "rule_of_5",
        },
    )
    conf.setdefault("use_radical_filter", False)
    conf.setdefault(
        "radical_filter",
        {
            "module": "filter.radical_filter",
            "class": "RadicalFilter",
        },
    )
    conf.setdefault("use_pubchem_filter", False)
    conf.setdefault(
        "pubchem_filter",
        {
            "module": "filter.pubchem_filter",
            "class": "PubchemFilter",
        },
    )
    conf.setdefault("use_sascore_filter", False)
    conf.setdefault(
        "sascore_filter",
        {
            "module": "filter.sascore_filter",
            "class": "SascoreFilter",
            "threshold": 3.5,
        },
    )
    conf.setdefault("use_ring_size_filter", False)
    conf.setdefault(
        "ring_size_filter",
        {
            "module": "filter.ring_size_filter",
            "class": "RingSizeFilter",
            "threshold": 6,
        },
    )
    conf.setdefault("use_pains_filter", False)
    conf.setdefault(
        "pains_filter",
        {
            "module": "filter.pains_filter",
            "class": "PainsFilter",
            "type": ["pains_a"],
        },
    )
    conf.setdefault("include_filter_result_in_reward", False)

    conf.setdefault(
        "model_setting",
        {
            "model_json": "model/model.tf25.json",
            "model_weight": "model/model.tf25.best.ckpt.h5",
        },
    )




    # conf.setdefault(
    #     "reward_setting",
    #     {
    #         "reward_module": "reward.Myreward",
    #         "reward_class": "MyReward",
    #     },
    # )
    conf.setdefault("batch_reward_calculation", False)
    conf.setdefault(
        "policy_setting",
        {
            "policy_module": "policy.ucb1",
            "policy_class": "Ucb1",
        },
    )
    conf.setdefault("token", "model/tokens.pkl")

    conf.setdefault("leaf_parallel", False)
    conf.setdefault("leaf_parallel_num", 4)

    conf.setdefault("save_checkpoint", False)
    conf.setdefault("restart", False)
    conf.setdefault("checkpoint_file", "chemtsv2.ckpt.pkl")

    conf.setdefault("neutralization", False)
    conf.setdefault("use_selfies", False)


def get_filter_modules(conf):
    pat = re.compile(r"^use.*filter$")
    module_list = []
    for k, frag in conf.items():
        if not pat.search(k) or not frag:
            continue
        _k = k.replace("use_", "")
        module_list.append(getattr(import_module(conf[_k]["module"]), conf[_k]["class"]))
    return module_list


def main():
    args = get_parser()
    with open(args.config, "r") as f:
        conf = yaml.load(f, Loader=yaml.SafeLoader)
    set_default_config(conf)
    os.makedirs(args.output_dir, exist_ok=True)
    os.environ["CUDA_VISIBLE_DEVICES"] = "-1" if args.gpu is None else args.gpu

    # set log level
    conf["debug"] = args.debug
    log_level = DEBUG if args.debug else INFO
    logger = get_logger(log_level, args.output_dir)
    if not args.debug:
        RDLogger.DisableLog("rdApp.*")




    #end config : time or num
    if conf["threshold_type"] == "time":  # To avoid user confusion
        conf.pop("generation_num")
    elif conf["threshold_type"] == "generation_num":
        conf.pop("hours")

    logger.info("========== Configuration ==========")
    for k, v in conf.items():
        logger.info(f"{k}: {v}")

    logger.info("===================================")

    #config filter
    # conf["filter_list"] = get_filter_modules(conf)
    #
    # conf["random_generator"] = (
    #     default_rng(conf["random_seed"]) if conf["fix_random_seed"] else default_rng()
    # )


    init_smiles_file=conf["init_smiles_file"]
    init_smiles_df=pd.read_csv(init_smiles_file)
    init_smiles=init_smiles_df.iloc[:,0]

    state = State(n_obj=conf['n_job'])
    mcts = MCTS(
        args=args,
        root_state=state,
        conf=conf,
        fragment_library=dict(),
        logger=logger,
    )
    mcts.update_fragment_library(init_smiles)
    mcts.search()
    logger.info("Finished!")


if __name__ == "__main__":
    main()
