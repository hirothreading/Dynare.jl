import json,glob,os,re,subprocess,csv,collections
B='/private/tmp/claude-501/s/064388718729/scratchpad/dsge_mod_survey/'
stm=json.load(open(B+'statements_all.json'))
models=[l.strip() for l in open(B+'list.txt')]
def mid(rel): return rel.replace('/','__')[:-4]
# ---- pass 1 (checkout 09cb3c0, stop at first error)
p1={}
for rel in models:
    i=mid(rel)
    r=dict(outcome='time limit',handler='',etype='',msg='',secs='')
    for l in open(B+'raw/logs/'+i+'.log',errors='replace'):
        if l.startswith('SURVEY_RESULT'):
            p=l.rstrip('\n').split('\t')
            r=dict(outcome=p[2],handler=p[3],etype=p[4],msg=p[5],secs=p[6])
    p1[rel]=r
# ---- pass 2 (HEAD 9526315, continue after failing statements)
p2={}
for rel in models:
    i=mid(rel)
    d=dict(stmts=[],native_ok=None,native_fail=None,native_first='',done=False,last_start='',model_ok=None,model_msg='')
    for l in open(B+'raw3/logs3/'+i+'.log',errors='replace'):
        p=l.rstrip('\n').split('\t')
        if l.startswith('SURVEY2_MODEL'): d['model_ok']=p[2]; d['model_msg']=p[3] if len(p)>3 else ''
        elif l.startswith('SURVEY2_START'): d['last_start']=p[3]+'#'+p[2]
        elif l.startswith('SURVEY2_STMT'):
            d['stmts'].append(dict(idx=int(p[2]),name=p[3],status=p[4],secs=p[5],err=p[6] if len(p)>6 else ''))
        elif l.startswith('SURVEY2_NATIVE'):
            d['native_ok']=int(p[2].split('=')[1]); d['native_fail']=int(p[3].split('=')[1]); d['native_first']=p[4] if len(p)>4 else ''
        elif l.startswith('SURVEY2_DONE'): d['done']=True
    p2[rel]=d
json.dump(dict(p1=p1,p2=p2),open(B+'parsed.json','w'),indent=1)
print(collections.Counter(v['outcome'] for v in p1.values()))
nofail=[r for r,v in p2.items() if v['done'] and all(s['status']!='FAIL' for s in v['stmts']) and (v['native_fail'] or 0)==0]
print('pass2 no failing statements and no failing natives:',nofail)
nonat=[r for r,v in p2.items() if v['done'] and all(s['status']!='FAIL' for s in v['stmts'])]
print('pass2 no failing non-native statements:',len(nonat), [r.split('/')[-1] for r in nonat])
print('killed:',[ (r,v['last_start']) for r,v in p2.items() if not v['done']])

# ======================= classification =======================
HANDLED={'calib_smoother','check','deterministic_trends','endval','estimated_params','estimated_params_init','estimation','histval','homotopy','initval','initval_file','load_params_and_steady_state','native','param_init','perfect_foresight_setup','perfect_foresight_solver','planner_objective','ramsey_constraints','ramsey_model','save_params_and_steady_state','occbin_constraints','occbin_setup','occbin_solver','shocks','steady','stoch_simul','verbatim'}
SS_OK={'order','irf','noprint','nar','nonstationary','periods','first_period','dr_cycle_reduction'}
EST_OK=set("datafile first_obs nobs plot_priors nograph nodiagnostic order mode_compute mode_file mh_replic mh_nblck mh_jscale mh_drop mh_conf_sig mh_init_scale_factor MCMC_jumping_covariance smoother filter_step_ahead smoothed_state_uncertainty presample lik_init prefilter optim_opt nodisplay endo_vars_for_moment_computations_in_estimation".split())
PF_OK={'noprint','print','homotopy','lmmcp.status','no_homotopy','maxit','tolf','tolx'}
STEADY_OK={'noprint','steady.maxit','solve_tolf','solve_tolx','homotopy_mode','homotopy_steps','steadystate.nocheck'}
CS_OK={'datafile','first_obs','last_obs'}
OCC_OK={'simul.periods','simul.check_ahead_periods'}
mat_cats=[('graphics (plot/figure/subplot/title/legend/...)',r'\b(plot|figure|subplot|title|legend|xlabel|ylabel|axis|xlim|ylim|hline|set|saveas|print|close)\s*\('),
 ('strmatch / var_list_ index lookup',r'\bstrmatch\s*\(|var_list_'),
 ('M_/oo_/options_ struct access',r'\b(M_|oo_|options_)\b'),
 ('set_param_value / get_param_value',r'\b(set_param_value|get_param_value)\s*\('),
 ('load/save .mat files',r'\b(load|save)\s*\('),
 ('fprintf/disp/printing',r'\b(fprintf|disp|dyntable|sprintf)\s*\('),
 ('dynare helper functions called from MATLAB (simult_, stoch_simul results, moments, hp filter, ...)',r'\b(simult_|cross_correlations|sample_hp_filter|variance_decomposition|dyn_ols|dseries|stoch_simul|evaluate_planner_objective|hpfilter|compute_.*|plot_.*|get_irf)\b'),
 ('matlab control flow (for/if/while/end)',r'^\s*(for|if|while|end|else|function)\b')]
nat={}
for rel,st in stm.items():
    ns=[s['string'] for s in st if s['statementName']=='native']
    cats=collections.Counter()
    for t in ns:
        for n,rx in mat_cats:
            if re.search(rx,t,re.M): cats[n]+=1
    nat[rel]=(len(ns),cats)
extss={}
for rel in models:
    d=os.path.dirname('/Users/hiro/GitHub/Dynare.jl/test/models/DSGE_mod/'+rel)
    base=os.path.basename(rel)[:-4]
    extss[rel]=os.path.exists(os.path.join(d,base+'_steadystate.m'))
PARTIAL={'Gali_2015/Gali_2015_chapter_2.mod':'nu','Jermann_1998/Jermann_1998.mod':'c_growth,i_growth','Sims_2012/Sims_2012_RBC.mod':'z1,z2,z3'}
def classify_fail(rel,s):
    n,e=s['name'],s['err']
    if e.startswith('Unrecognized statement'):
        return 'unsupported statement: '+e.split()[2]
    if 'Cannot `convert` an object of type Nothing' in e:
        if extss[rel]: return 'steady state: external <model>_steadystate.m (MATLAB file) not usable'
        if rel in PARTIAL: return 'steady state: partial steady_state_model (not used as start/fixed values), no initval'
        if rel.endswith('Gali_2015_chapter_6_5.mod'): return 'steady state: steady_state_model that only assigns parameters'
        return 'steady state: solver fails (unexplained)'
    if 'dynamicws' in e: return 'BUG stoch_simul!: UndefVarError dynamicws (order>1 path)'
    if 'perfect_foresight_initialization!' in e: return 'BUG perfect_foresight: initialization! no method for Matrix{Union{Missing,Float64}}'
    if 'PATH' in e: return 'perfect_foresight lmmcp needs PATHSolver loaded (not in project env)'
    if e.startswith('UndefVarError'): return 'cascade: variable defined by inline MATLAB (UndefVarError)'
    if 'LAPACKException' in e: return 'numerical: LAPACKException(6) in stoch_simul (Collard_2001)'
    if 'vFstar is singular' in e: return 'calib_smoother: vFstar is singular'
    if 'parse_prior_distribution' in e and 'Val{0}' in e: return 'estimated_params: prior shape 0 (no prior) unsupported'
    if 'Beta distribution' in e: return 'estimated_params: Beta prior with mean >1 rejected'
    if e.startswith('estimation: option'): return 'estimation option: '+e.split('option ')[1].split(' is not')[0]
    return 'other: '+n+': '+e[:80]
rows=[]
blockers={}
for rel in models:
    folder,file=os.path.dirname(rel),os.path.basename(rel)
    a=p1[rel]; b=p2[rel]
    # static unsupported
    uns=collections.OrderedDict()
    for s in stm[rel]:
        n=s['statementName']
        if n not in HANDLED: uns['statement '+n]=uns.get('statement '+n,0)+1
        o=s.get('options',{}) if isinstance(s.get('options'),dict) else {}
        if n=='stoch_simul':
            for k in o:
                if k not in SS_OK: uns.setdefault('stoch_simul option %s (silently ignored)'%k,1)
            if o.get('order',1)>1: uns.setdefault('stoch_simul order=%d (state of order>1: see pass 2)'%o['order'],1)
        elif n=='estimation':
            for k,v in o.items():
                if k not in EST_OK: uns.setdefault('estimation option %s'%k,1)
                if k=='mode_compute' and v not in (0,4,5): uns.setdefault('estimation mode_compute=%s'%v,1)
                if k=='datafile': uns.setdefault('estimation datafile=%s (no extension: .mat/.xls/.m reader needed unless a .csv)'%v,1) if not str(v).endswith('.csv') else None
        elif n=='perfect_foresight_solver':
            for k in o:
                if k not in PF_OK: uns.setdefault('perfect_foresight_solver option %s (silently ignored)'%k,1)
        elif n=='steady':
            for k in o:
                if k not in STEADY_OK: uns.setdefault('steady option %s (silently ignored)'%k,1)
        elif n=='calib_smoother':
            for k in o:
                if k not in CS_OK: uns.setdefault('calib_smoother option %s'%k,1)
        elif n in('occbin_setup','occbin_solver'):
            for k in o:
                if k not in OCC_OK: uns.setdefault('%s option %s'%(n,k),1)
        elif n=='estimated_params':
            for p in s.get('params',[]):
                if p.get('prior_distribution') in (0,7): uns.setdefault('estimated_params prior shape %s'%p.get('prior_distribution'),1)
        elif n=='verbatim': uns.setdefault('verbatim block (MATLAB code skipped silently)',1)
    ns,cats=nat[rel]
    if ns: uns['inline MATLAB: %d native statements'%ns]=ns
    for c,k in cats.items(): uns['  inline MATLAB construct: %s (%d)'%(c,k)]=k
    if extss[rel]: uns['external MATLAB steady-state file <model>_steadystate.m']=1
    # pass-2 summary
    fails=[s for s in b['stmts'] if s['status']=='FAIL']
    fcat=collections.OrderedDict()
    for s in fails:
        fcat.setdefault(classify_fail(rel,s),[]).append(s['idx'])
    if (b['native_fail'] or 0): fcat['inline MATLAB (native) statements that fail to evaluate: %d of %d'%(b['native_fail'],(b['native_ok'] or 0)+b['native_fail'])]=[]
    if not b['done']: fcat['TIME LIMIT (2 min) at statement %s'%b['last_start']]=[]
    blockers[rel]=fcat
    if a['outcome']=='time limit': stop='(killed after 120 s)'
    elif a['outcome']=='ran to the end': stop=''
    else:
        m=re.match(r'Unrecognized statement (\S+)',a['msg'])
        stop=m.group(1) if m else a['handler']
        if m and m.group(1)=='native': stop='native (inline MATLAB)'
    rows.append(dict(folder=folder,file=file,outcome_pass1=a['outcome'],stopped_at=stop,error=(a['etype']+': '+a['msg'])[:300] if a['outcome']=='error' else '',seconds=a['secs'],
        pass2_statements='%d ok / %d failed'%(sum(s['status']=='ok' for s in b['stmts']),len(fails)),
        pass2_native='%s ok / %s failed'%(b['native_ok'],b['native_fail']),
        pass2_failures=' || '.join(f"{k} [stmt {','.join(map(str,v))}]" if v else k for k,v in fcat.items()),
        unsupported_commands_options=' | '.join(f'{k}' for k in uns)))
with open(B+'survey.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
# ---- summary counts
print('\n== pass1 outcomes', collections.Counter(r['outcome_pass1'] for r in rows))
print('== pass1 stopped at', collections.Counter(r['stopped_at'] for r in rows if r['stopped_at']).most_common())
# pass 2 blockers: items by number of models
item=collections.defaultdict(set)
for rel,f in blockers.items():
    for k in f:
        key=re.sub(r'at statement.*','',k); key=re.sub(r': \d+ of \d+','',key)
        item[key].add(rel)
print('\n== blockers (pass 2, HEAD), models affected / models where it is the only blocker')
for k,v in sorted(item.items(),key=lambda kv:-len(kv[1])):
    sole=[r for r in v if len(blockers[r])==1]
    print(len(v),len(sole),k)
clean=[r for r in models if not blockers[r]]
print('\nclean (no failing stmt, no failing native, finished):',clean)
json.dump({r:list(v.keys()) for r,v in blockers.items()},open(B+'blockers.json','w'),indent=1)

print('\n== inline-MATLAB construct categories: models using them (of %d models with natives)'%sum(1 for r in models if nat[r][0]))
cc=collections.Counter()
for r in models:
    for c in nat[r][1]: cc[c]+=1
for c,n in cc.most_common(): print(n,c)
print('\n== clean models, statements run')
for r in models:
    b=p2[r]
    nonnat=[s for s in b['stmts'] if s['status']=='ok']
    if r in clean or all(s['status']!='FAIL' for s in b['stmts']):
        agg=collections.Counter(s['name'] for s in nonnat)
        opts=[(s['statementName'],s.get('options')) for s in stm[r] if s['statementName'] in('stoch_simul','steady','check','perfect_foresight_setup','perfect_foresight_solver','estimation','initval','endval','ramsey_model','planner_objective','shocks','occbin_solver','occbin_setup','occbin_constraints')]
        print(r.split('/')[-1],dict(agg),'natives ok/fail',b['native_ok'],b['native_fail'])
        for o in opts:
            if o[0] in('stoch_simul','perfect_foresight_setup','perfect_foresight_solver'): print('     ',o)

# ---- ranking B: assume inline MATLAB (native) statements and the UndefVar cascades they cause were skipped
def items_nonnative(rel):
    out=set()
    for k in blockers[rel]:
        if k.startswith('inline MATLAB') or k.startswith('cascade'): continue
        k2=re.sub(r' at statement.*','',k)
        k2=re.sub(r'^unsupported statement: write_latex_\w+','unsupported statement: write_latex_* (4 commands)',k2)
        out.add(k2)
    return out
B_items={r:items_nonnative(r) for r in models}
print('\n== ranking B: if inline MATLAB were skipped; models where each item occurs / where it is the only item')
cnt=collections.Counter(); sole=collections.Counter()
for r,s in B_items.items():
    for i in s: cnt[i]+=1
    if len(s)==1: sole[next(iter(s))]+=1
for i,n in cnt.most_common(): print(n,sole[i],i)
free=[r for r,s in B_items.items() if not s]
print('models with no blocker besides inline MATLAB:',len(free))
# greedy
remaining=set(models)-set(free); chosen=[]; cur=set(); total=len(free)
sets={r:set(s) for r,s in B_items.items()}
print('\n== greedy (add the item that frees most models)')
while True:
    best=None;bn=0
    cand=set().union(*[sets[r] for r in remaining]) if remaining else set()
    for it in cand:
        n=sum(1 for r in remaining if sets[r]<= (cur|{it}))
        if n>bn: best,bn=it,n
    if best is None: break
    cur.add(best); newly=[r for r in remaining if sets[r]<=cur]
    remaining-=set(newly); total+=len(newly)
    print(f'+{len(newly)} (cum {total}): {best}')
print('left blocked:',len(remaining))
