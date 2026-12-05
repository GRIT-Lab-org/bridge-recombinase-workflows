# Contributors: Zi Jia Goh and Siyou He
"""Adjacent tree-unit balancing; no reference memberships or PDF input."""
import heapq
import numpy as np
from scipy.cluster.hierarchy import leaves_list

class Balancer:
    def __init__(self,matrix,tree,labels,max_size=80):
        self.matrix=matrix;self.tree=tree;self.labels=labels;self.max_size=max_size
        self.order=leaves_list(tree).astype(int)
        n=len(labels);spans=[None]*(2*n-1)
        for position,leaf in enumerate(self.order):spans[leaf]=(position,position+1)
        for i,(a,b,_,_) in enumerate(tree):spans[n+i]=(spans[int(a)][0],spans[int(b)][1])
        todo=[2*n-2];units=[]
        while todo:
            node=todo.pop();s,e=spans[node]
            if e-s<=max_size:units.append((s,e))
            else:
                a,b=tree[node-n,:2].astype(int);todo.extend([int(b),int(a)])
        self.initial=units;self.cache={}

    def similarity(self,s,m,e):
        key=(s,m,e)
        if key not in self.cache:
            self.cache[key]=float(self.matrix[np.ix_(self.order[s:m],self.order[m:e])].mean())
        return self.cache[key]

    def merge(self,groups,stage,threshold,preferred_min,target,
              rescue_policy='smallest',target_policy='gain',gain_rule='sum',rescue_rule='either',target_rule='any',priority_weight=1,adequate_threshold=None):
        # Configurable adjacent-merge priorities, including the final fitted
        # rule. Heap invalidation replaces repeated global candidate rescans.
        n=len(groups);starts=[g[0] for g in groups];ends=[g[1] for g in groups]
        prev=list(range(-1,n-1));nxt=list(range(1,n))+[-1]
        alive=[True]*n;version=[0]*n;heap=[]
        def push(i):
            if i<0 or not alive[i]:return
            j=nxt[i]
            if j<0:return
            na=ends[i]-starts[i];nb=ends[j]-starts[j];total=na+nb
            if total>self.max_size:return
            if stage=='rescue':
                if min(na,nb)>=preferred_min:return
                if rescue_rule=='both' and max(na,nb)>=preferred_min:return
            else:
                if target_rule=='both_below_target' and max(na,nb)>=target:return
                if target_rule=='one_below_min' and min(na,nb)>=preferred_min:return
                if target_rule=='both_below_min' and max(na,nb)>=preferred_min:return
                errors=[abs(target-na),abs(target-nb)]
                old_error={'sum':sum(errors),'max':max(errors),'min':min(errors),'mean':sum(errors)/2,
                           'squared':sum(x*x for x in errors),
                           'weighted':na*errors[0]+nb*errors[1],
                           'weighted_squared':na*errors[0]**2+nb*errors[1]**2}[gain_rule]
                new_error=(target-total)**2 if gain_rule=='squared' else total*abs(target-total) if gain_rule=='weighted' else total*(target-total)**2 if gain_rule=='weighted_squared' else abs(target-total)
                improvement=old_error-new_error
                if improvement<=0:return
            sim=self.similarity(starts[i],ends[i],ends[j])
            if sim<threshold:return
            if stage=='target' and adequate_threshold is not None and min(na,nb)>=preferred_min and sim<adequate_threshold:return
            if stage=='rescue':
                key={'smallest':(min(na,nb),-sim,abs(target-total),starts[i]),
                     'similarity':(-sim,min(na,nb),starts[i]),
                     'left':(starts[i],-sim),
                     'closest_target':(abs(target-total),-sim,starts[i]),
                     'smallest_target':(min(na,nb),abs(target-total),-sim,starts[i]),
                     'largest_small':(-min(na,nb),-sim,starts[i]),
                     'both_first':(max(na,nb)>=preferred_min,min(na,nb),-sim,starts[i])}[rescue_policy]
            else:
                key={'gain':(-improvement,-sim,starts[i]),
                     'gain_left':(-improvement,starts[i],-sim),
                     'gain_right':(-improvement,-starts[i],-sim),
                     'gain_size':(-improvement,abs(target-total),-sim,starts[i]),
                     'gain_small':(-improvement,min(na,nb),-sim,starts[i]),
                     'gain_large':(-improvement,-min(na,nb),-sim,starts[i]),
                     'gain_times_sim':(-improvement*sim,-sim,starts[i]),
                     'gain_per_member':(-improvement/total,-sim,starts[i]),
                     'gain_plus_sim':(-improvement/target-priority_weight*sim,-sim,starts[i]),
                     'similarity':(-sim,-improvement,starts[i]),
                     'left':(starts[i],-sim),
                     'closest_target':(abs(target-total),-sim,starts[i]),
                     'smallest':(min(na,nb),-sim,starts[i])}[target_policy]
            heapq.heappush(heap,(key,i,j,version[i],version[j]))
        for i in range(n-1):push(i)
        while heap:
            _,i,j,vi,vj=heapq.heappop(heap)
            if not alive[i] or not alive[j] or nxt[i]!=j or version[i]!=vi or version[j]!=vj:continue
            ends[i]=ends[j];nxt[i]=nxt[j];alive[j]=False;version[i]+=1
            if nxt[i]>=0:prev[nxt[i]]=i
            push(prev[i]);push(i)
        return [(starts[i],ends[i]) for i in range(n) if alive[i]]
