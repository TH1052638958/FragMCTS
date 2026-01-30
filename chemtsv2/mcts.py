import os
import sys
import time

import numpy as np
import pandas as pd
from math import log, sqrt
import pickle
import random
from openai import OpenAI
from openai.types.chat import completion_create_params
import json
import importlib
from chemtsv2.utils import extract_SMILES
# from reward.EGFR_MET_reward import evaluate_smiles
from chemtsv2.utils import back_propagation
from chemtsv2.utils import get_fragment
import copy
from chemtsv2.utils import dominated
from rdkit import Chem




class State:
    def __init__(self, fragment_list=[], parent=None,n_obj=8):
        self.fragment_list = fragment_list #fragment path
        self.visits = 0
        self.n_obj=n_obj
        #self.total_reward = 0
        self.total_reward = np.zeros(n_obj)
        self.parent_node = parent
        self.child_nodes = []

    def clone(
        self,
        include_visit=False,
        include_total_reward=False,
        include_parent_node=False,
        include_child_node=False,
    ):
        st = State()
        st.fragment_list = self.fragment_list[:]
        st.n_obj=self.n_obj
        st.visits = self.visits if include_visit else 0
        st.total_reward = self.total_reward if include_total_reward else np.zeros(self.n_obj)
        st.parent_node = self.parent_node if include_parent_node else None
        st.child_nodes = self.child_nodes if include_child_node else []
        return st

    def add_fragment(self, fragment):
        self.fragment_list.append(fragment)


class Node:
    def __init__(self ,state=None, conf=None):

        self.state = state
        self.conf = conf

    def select_node(self):#单节点选择，而非选择到底，使用时循环调用

        #是否为最终节点，是则返回最终节点
        if self.state.child_nodes==[]:
            return self
        else:
            #随机返回一个不被支配的节点
            best_d = dict()
            for i in range(len(self.state.child_nodes)):
                n = self.state.child_nodes[i]

                exploit = n.state.total_reward / n.state.visits
                explore = 0.5*sqrt(log(n.state.parent_node.state.visits) / n.state.visits)
                # explore = math.sqrt(2.0 * math.log(self.state.visits) + 0.5 * math.log(len(self.state.total_reward)) / float(n.state.visits))


                score = exploit + explore * 0.2  # 可以调整系数
                print('Child node',i)
                print(exploit, explore,score)
                best_d[n] = score
            first_run = True
            last_len = len(best_d)
            # 删除子节点中的被支配节点
            while len(best_d) != last_len or first_run:
                first_run = False
                last_len = len(best_d)
                keys = list(best_d.keys())
                keys_to_delete = []
                for i in range(len(keys)):
                    node1 = keys[i]
                    score1 = np.array(best_d[node1])
                    for j in range(len(keys)):
                        node2 = keys[j]
                        score2 = np.array(best_d[node2])
                        if dominated(score1,score2):
                            keys_to_delete.append(node1)
                for k in keys_to_delete:
                    best_d.pop(k, None)
            best_children = list(best_d.keys())
            result=random.choice(best_children)

            print(best_d[result],'is selected')
            return result

    def add_node(self, m, state):
        state.parent_node = self
        state.fragment_list.append(m)
        node = Node(state=state, conf=self.conf)
        self.state.child_nodes.append(node)
        return node

    def update(self, reward):
        self.state.visits += 1
        self.state.total_reward += np.array(reward,dtype='float64')#将reward的值累加到对象的total_reward变量中

    def expend(self,fragment_lib):
        new_node_list=[]
        '''
        记录路径全拓展
                for i in fragment_lib:
            expended_label=False
            for j in self.state.child_nodes:
                if j.state.fragment_list[-1] ==i:
                    expended_label=True
                    break
            if not expended_label :
                state_new=self.state.clone()
                new_node=self.add_node(i,state_new)
                new_node_list.append(new_node)
        
        '''
        #只拓展最终选的节点
        for i in fragment_lib:
            expended_label=False
            if i in self.state.fragment_list:
                expended_label=True
            if not expended_label:
                state_new=self.state.clone()
                new_node=self.add_node(i,state_new)
                new_node_list.append(new_node)
        return new_node_list











class MCTS:
    def __init__(
        self,
        args,
        root_state,
        conf,
        fragment_library,
        logger,
        reward_calculator=None,
        policy_evaluator=None


    ):
        self.start_time = time.time()
        self.rootnode = Node(state=root_state, conf=conf)
        self.conf = conf
        self.args=args
        self.logger=logger
        self.fragment_library=fragment_library

        self.reward_calculator = reward_calculator
        self.policy_evaluator = policy_evaluator

        self.fragment_library_selected = dict()
        self.valid_smiles_list = []
        self.depth_list = []
        self.objective_values_list = []
        self.reward_values_list = []
        self.elapsed_time_list = []
        self.generated_dict = {}  # dictionary of generated compounds
        self.generated_id_list = []
        self.filter_check_list = []
        self.total_valid_num = 0
        self.evaluate_function_name=self.conf['reward']['module']
        a = importlib.import_module(self.evaluate_function_name)
        self.evaluate_smiles = a.evaluate_smiles






    def simulate(self,node,complete_prompt=False):

        fragment_random=copy.deepcopy(node.state.fragment_list)
        random.shuffle(fragment_random)
        fragment_prompt=",".join(fragment_random)
        if complete_prompt:
            prompt='You are an expert medicinal chemist specializing in molecular architecture. Act as a molecular generator. I will provide you with one or more chemical fragments in SMILES format [{}]. Your goal is to generate n drug-like, and chemically stable molecules.The final molecule must incorporate m fragments in provided fragments list at least.Return the generated molecules in standard SMILES format.Do not generate any other texts.'.format(fragment_prompt)
        else:
            prompt = "Generate a novel valid drug-like molecule SMILES which contains one fragment of [{}] at least and do not generate any English text.".format(fragment_prompt)
        os.environ["OPENAI_BASE_URL"] = self.conf['plantform_url']
        os.environ["OPENAI_API_KEY"] = self.conf['api_key']
        model_engine =self.conf['model_engine'] # You can choose a different model if desired
        client = OpenAI()
        time_out = 0
        new_mol = None
        while True:
            if new_mol !=None:
                break
            try:
                print(prompt)
                completion = client.chat.completions.create(
                    model=model_engine,
                    messages=[
                        {"role": "user", "content": prompt}],
                    #n=1,
                    #max_tokens=60,
                    temperature=self.conf['temperature'],
                    #stop="!",
                    #user="user"
                    stream=False
                )
                new_mol = json.loads(completion.model_dump_json())["choices"][0]["message"]["content"]
                new_mol=extract_SMILES(new_mol)
                mol = Chem.MolFromSmiles(new_mol)
                if mol==None:
                    raise ValueError('invalid SMILES')
                if '.' in new_mol:
                    raise ValueError('invalid SMILES')
            except Exception as e:
                print(f'API ERROR:{e},retrying.......')
                time_out=time_out+1
                new_mol=None
                if time_out >5:
                    break
                else:
                    continue
        return new_mol


    def update_fragment_library(self,new_mol):
        evaluate_smiles = self.evaluate_smiles
        self.logger.info('updating the fragment library...')
        new_fragment=[]
        #debug


        for mol in new_mol:
            try:
                new_fragment=new_fragment+get_fragment(mol,'BRICS')
            except:
                self.logger.info('Can not extract fragment for mol')
            #debug
            # new_fragment.append(mol)


        for frag in new_fragment:
            #去重
            if frag in self.fragment_library:
                continue
            else:
                self.fragment_library[frag]=evaluate_smiles(frag,out_path=self.args.output_dir)
        self.logger.info('selecting the fragment...')

        if self.args.fragment==0:

            #利用帕累托选择片段
            #选择非支配片段
            fragment_to_delete=[]
            fragment_to_filte=list(self.fragment_library.keys())
            for i in range(len(fragment_to_filte)):
                node1 =fragment_to_filte[i]
                score1 = np.array(self.fragment_library[node1])
                for j in range(len(fragment_to_filte)):
                    node2 = fragment_to_filte[j]
                    score2 = np.array(self.fragment_library[node2])
                    if dominated(score1, score2):
                        fragment_to_delete.append(node2)
            for k in fragment_to_delete:
                self.fragment_library.pop(k, None)

            #随机选择10个片段
            self.fragment_library_selected=dict()
            fs=self.fragment_library.keys()
            if len(fs)<10:

                num_to_sample=len(fs)
            else:
                num_to_sample=10
            fs_selected=random.sample(fs,num_to_sample)
            for k in fs_selected:
                self.fragment_library_selected[k]=self.fragment_library[k]
        elif self.args.fragment==1:
            #'''
            #利用加权选择片段：
            fragment_to_filte = list(self.fragment_library.keys())
            scores=[]
            for i in fragment_to_filte:
                scores.append(sum(self.fragment_library[i]))
            fragment_score_np = np.array(scores)
            self.logger.info('top 30...')
            indx = list(fragment_score_np.argsort()[-30:])

            new_library = dict()
            score_to_sample=[]
            fragment_to_sample=[]
            for i in indx:
                new_library[fragment_to_filte[i]]=self.fragment_library[fragment_to_filte[i]]
                score_to_sample.append(fragment_score_np[i])
                fragment_to_sample.append(fragment_to_filte[i])


            score_to_sample=np.array(score_to_sample)

            weight=score_to_sample/sum(score_to_sample)
            self.logger.info('random 10...')
            fragment_sampled=np.random.choice(fragment_to_sample,size=10,replace=False,p=weight)

            self.fragment_library_selected=dict()
            for f in fragment_sampled:
                self.fragment_library_selected[f]=self.fragment_library[f]
            #'''









    def search(self):
        """"init search tree"""
        iter=0
        evaluate_smiles = self.evaluate_smiles
        fragment_record=[]
        """begin loop"""
        print(self.conf['basic']['threshold']['generation_num'])
        while (self.total_valid_num <= self.conf['basic']['threshold']['generation_num']):
            iter=iter+1
            self.logger.info('Iter:{}'.format(iter))
            node_to_expand=[]
            node_to_simulate=[]
            node=self.rootnode
            """selection step"""
            self.logger.info('selection step')
            node_to_expand.append(node)
            while node.state.child_nodes!=[]:
                child_selected=node.select_node()
                node_to_expand.append(child_selected)
                node=child_selected

            """expansion step"""
            """
            #全程拓展还是拓展最终节点
            for n in node_to_expand:
                child_expended=n.expend(self.fragment_library)
                node_to_simulate.append(child_expended)
            """
            self.logger.info('expansion step')
            child_expended=node_to_expand[-1].expend(self.fragment_library_selected)
            node_to_simulate=child_expended
            #保证至少有两个片段
            # if iter==1:
            #     continue

            """simulation step"""
            self.logger.info('simulation step')

            for n in node_to_simulate:
                self.logger.info('simulationing')
                new_mol_list = []
                score_tem=[]
                num_fragment=len(n.state.fragment_list)
                simulate_num=int(num_fragment*(num_fragment-1)/2)
                if num_fragment==1:
                    simulate_num=1
                for k in range(simulate_num):
                    new_mol=self.simulate(n)
                    if (new_mol==None) or (new_mol in self.valid_smiles_list):
                        continue
                    score=evaluate_smiles(new_mol,out_path=self.args.output_dir)
                    if score==None:
                        continue
                    else:
                        score_tem.append(score)
                    if new_mol not in self.valid_smiles_list:
                        self.valid_smiles_list.append(new_mol)
                        new_mol_list.append(new_mol)
                        fr=",".join(n.state.fragment_list)
                        fragment_record.append(fr)
                        self.objective_values_list.append(score)
                    else:
                        continue
                    if len(self.valid_smiles_list)%100==0:
                        self.objective_values_list1 = np.array(self.objective_values_list)
                        result_dict = dict()
                        result_dict['smiles'] = self.valid_smiles_list
                        for job in range(int(self.conf['n_job'])):
                            result_dict[str(job)] = self.objective_values_list1[:, job]
                        result_dict['fragment']=fragment_record
                        df = pd.DataFrame(result_dict)
                        a=len(self.valid_smiles_list)/100
                        result_file = os.path.join(self.args.output_dir, 'result_{}.csv'.format(str(a)))
                        df.to_csv(result_file, index=False)

                avg_score=np.mean(score_tem,axis=0)
                self.objective_values_list1 = np.array(self.objective_values_list)

                """backpropation step"""
                self.logger.info('backprotation step')
                back_propagation(n,avg_score,self.logger)
                self.logger.info('update_fragment_library')
                self.update_fragment_library(new_mol_list)
                self.logger.info('finished update_fragment_library')
            result_dict=dict()
            result_dict['smiles']=self.valid_smiles_list
            result_dict['fragment']=fragment_record
            for job in range(int(self.conf['n_job'])):
                result_dict[str(job)]=self.objective_values_list1[:, job]
            df=pd.DataFrame(result_dict)
            result_file = os.path.join(self.args.output_dir, 'result_iter_{}.csv'.format(str(iter)))
            df.to_csv(result_file, index=False)
            self.total_valid_num=len(self.valid_smiles_list)
        self.objective_values_list=np.array(self.objective_values_list)
        # df = pd.DataFrame({'smile': self.valid_smiles_list, 'EGFR': self.objective_values_list1[:, 0],
        #                    'MET': self.objective_values_list1[:, 1],
        #                    'Sol': self.objective_values_list1[:, 2],
        #                    'Per': self.objective_values_list1[:, 3], 'Meta': self.objective_values_list1[:, 4],
        #                    'Tox': self.objective_values_list1[:, 5],
        #                    'QED': self.objective_values_list1[:, 6], 'SA': self.objective_values_list1[:, 7]})
        result_dict = dict()
        result_dict['smiles'] = self.valid_smiles_list
        for job in range(int(self.conf['n_job'])):
            result_dict[str(job)] = self.objective_values_list1[:, job]
        result_dict['fragment']=fragment_record
        df = pd.DataFrame(result_dict)
        result_file=os.path.join(self.args.output_dir,'result.csv')
        df.to_csv(result_file,index=False)









