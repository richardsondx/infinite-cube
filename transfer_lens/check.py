"""Independent formula checks, failure controls and CLI replay."""
import itertools
import json
import runpy
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

root = Path(__file__).resolve().parent
cli = root/'kit.py'
api = runpy.run_path(str(cli))
out = {}


def check(ok):
    if not ok:
        raise AssertionError('regression')


def fails(name,*args):
    try:
        api[name](*args)
    except ValueError:
        return
    raise AssertionError(name)


with tempfile.TemporaryDirectory() as temp:
    for name in api['kits']:
        def stage(action,success=True):
            r = subprocess.run([sys.executable,'-I',str(cli),name,action,'--work',temp],
                               text=True,capture_output=True)
            check((r.returncode==0)==success)
            return r.stdout
        for action in ('doctor','launch','drive'):
            stage(action)
        out[name] = json.loads(stage('evidence'))
        check(json.loads(stage('show'))==out[name])
        (Path(temp)/name/'report.json').write_text('{}')
        stage('evidence',False)
        stage('cleanup')
    check(not list(Path(temp).iterdir()))

results = {k:v['result'] for k,v in out.items()}
l,u = map(Q,results['circle']['ratio'])
check(Q(23,100)<l<u<Q(1,4))
for key,value in [('top',2),('second',1),('ratio',Q(1,2))]:
    l,u = map(Q,results['transfer'][key])
    check(l<=value<=u)
g = [[1,0],[0,1]]
check(api['transfer'](g,g,0,0,16)['ratio'][1]==1)
check(api['transfer'](g,g,1,0,16)['ratio'] is None)
fails('transfer',[[1,1],[1,1]],g,0,0,10)
fails('transfer',g,[[0,1],[1,0]],0,0,10)
fails('transfer',g,g,-1,0,10)
# Every two-by-two sign pattern, including off-diagonal pivots.
for a,b,c in itertools.product(range(-3,4),repeat=3):
    det = a*c-b*b
    neg = 1 if det<0 else (1+int(det>0) if a+c<0 else 0)
    count,null,v = api['inertia']([[Q(a),Q(b)],[Q(b),Q(c)]])
    check(count==neg and null==(int(det==0)+int(a==b==c==0)))
    if neg:
        x,y = v
        check(a*x*x+2*b*x*y+c*y*y<0)
check(results['leakage']['coupling2']==[['1/25']*2]*2 and results['leakage']['covered'])
fails('leakage',[[1]],[['1/2']],[[0]],'3/4','1/2')
check(results['leakage']['spent']=='29/50' and results['leakage']['omitted_upper']=='1/2')
for trace,covered in [('1/2',True),('2',False)]:
    check(api['leakage']([[1]],[['1/2']],[['1/4']],'3/4',trace2=trace)['covered']==covered)
fails('leakage',[[1]],[['1/2']],[['1/4']],'3/4',None,'1/5')
comp = results['complement']
check(not comp['covered'] and Q(comp['charged'])>Q(comp['available']))
l,u = map(Q,comp['omitted_ceiling'])
check(l<=Q(3,10)<=u)
check(api['complement']([[1]],[['3/5']],[['1/20']],'2/5','4/5')['covered'])
check(results['soft']['nominal_quotient']=='11/13')
soft = api['soft']
mom = [[[1]],[['1/2']],[['5/16']],[['7/32']]]
# Equal mass on 1/4 and 3/4. A linear filter beats the raw mean.
check(soft(mom,'2/3')['excluded_for_supplied_measure'])
check(not soft(mom,'3/4')['excluded_for_supplied_measure'])
check(not soft(mom,'2/3','1/10')['excluded_for_supplied_measure'])
fails('soft',[[[1]],[[2]]],'1/2')
check(soft([g,g],'9/10','1/100')['rank_above_target_lower']==2)
check(soft([g,g],'9/10','1/10')['rank_above_target_lower']==0)
check(results['loss']['loss']==['4/9','4/9'])
check(api['loss'](1,4,1,[[1,1],[1,1]])['loss']==[0,0])
check(api['loss'](1,4,1,[[1,1],[-1,-1]])['loss']==[1,1])
check(api['loss'](1,4,1,[[1,2],[-1,1]])['loss']==[0,1])
fails('loss',1,4,1,[[1,1],[2,2]])
fails('loss',1,5,1,[[1,1],[1,1]])
check(results['signed']['surviving']==['-1099/9000','-99/1000'])
fails('signed',[1,0],[0,1],0)
print(json.dumps(out,indent=2,sort_keys=True))
