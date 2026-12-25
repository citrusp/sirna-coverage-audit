"""Offline two-stage review. Keep all output in a private directory."""
import argparse,sys,os,json,subprocess,shutil
from pathlib import Path
from fit import fit,ROOT,C,sha
from reproduce import manifest,check,numeric
from bridge import reconcile
from portable import compare,confirm_ledger
from study.tables import export

def launch(script,*args):
 subprocess.run([sys.executable,'-Bu',str(script),*map(str,args)],check=True)
def summarize(run):
 code=run/'study'
 code.mkdir(exist_ok=True)
 for n in ['statistics_v8','influence_v8','audit_v8','crossfold','weights','check_v9']:
  script=code/(n+'.py')
  shutil.copyfile(C/script.name,script)
  launch(script)
def verify(run,tolerate):
 confirm_ledger(run)
 modes={name:compare(run/name,'study/'+name,h,not tolerate)
        for name,h in manifest(C/'expected.sha256').items()}
 print('Study verified:',len(modes),'byte-identical:',list(modes.values()).count('exact'))
 return dict(study=modes)
def report(args):
 out=args.out
 run=out/'fit'
 stamp=json.loads((run/'sources.json').read_text())
 check(run/'projection.sqlite',stamp['projection'])
 for name,h in stamp['inputs'].items():check(args.inputs/name,h)
 for name,h in stamp['code'].items():check((ROOT if name=='fit.py' else C)/name,h)
 summarize(run)
 reconcile(run)
 verified=verify(run,args.numeric)
 launch(C/'sirbench.py',args.inputs/'siRBench-data.zip',out/'sirbench')
 launch(C/'davis.py',args.inputs/'Supplemental Tables.xlsx',out/'davis')
 panels=out/'panels'
 export(run,out,panels)
 for ref in (ROOT/'panels').glob('*.csv'):
  if ref.name=='archive_counts.csv':
   launch(C/'archives.py',args.inputs,run/'projection.sqlite',panels/ref.name)
   numeric(panels/ref.name,ref)
  elif args.numeric:numeric(panels/ref.name,ref)
  else:check(panels/ref.name,sha(ref))
 audit=out/'audit'
 launch(ROOT/'reproduce.py','--refit',run,'--en',args.inputs,'--pg',args.pg,'--out',audit,*([] if args.numeric else ['--strict']))
 launch(ROOT/'precision.py',audit,out/'precision.csv')
 check(out/'precision.csv',sha(ROOT/'precision.csv'))
 launch(ROOT/'draw.py',out/'figures',panels,audit)
 for n in ['1','2','3','4','S1','S2']:
  for ext in ['pdf','svg','png']:
   assert (out/'figures'/('Fig'+n+'.'+ext)).stat().st_size>1000
 verified['output_sha256']={str(p.relative_to(out)):sha(p) for part in ('fit/data','fit/results','panels','figures','audit/v10/results','audit/v10_bounded/results') for p in sorted((out/part).glob('*')) if p.is_file()}
 verified.update(mode='portable' if args.numeric else 'exact',archived=['Fig1B cross-publication recurrence QC subset (210 duplexes)'],layers=sha(run/'data/layers.csv'))
 (out/'verification.json').write_text(json.dumps(verified,indent=2))
 print('Completed private replay. See verification.json.')
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Do not disable assertions')
 ap=argparse.ArgumentParser(description=__doc__)
 for x in ['inputs','out','pg']:ap.add_argument('--'+x,type=Path,required=True)
 ap.add_argument('--from-fit',action='store_true',help='Reuse a completed fit only, before downstream analysis')
 mode=ap.add_mutually_exclusive_group()
 mode.add_argument('--numeric',action='store_true',default=True,help='Portable checks (default)')
 mode.add_argument('--strict',dest='numeric',action='store_false',help='Require byte-identical reference tables')
 a=ap.parse_args()
 for k in ['inputs','out','pg']:setattr(a,k,getattr(a,k).resolve())
 if a.out==ROOT or ROOT in a.out.parents:ap.error('Keep private output outside this package')
 for name,h in manifest(ROOT/'SHA256SUMS.txt').items():check(ROOT/name,h)
 for name,h in manifest(ROOT/'upstream.sha256').items():
  base,leaf=name.split('/')
  check((a.inputs if base=='inputs' else a.pg)/leaf,h)
 if a.from_fit:
  if not (a.out/'fit/sources.json').is_file() or any((a.out/x).exists() for x in ['audit','verification.json','fit/results']):ap.error('Use a fresh output directory containing only a completed fit/')
 else:
  a.out.mkdir(parents=True,exist_ok=False)
 os.environ['MPLCONFIGDIR']=str(a.out/'mpl')
 if not a.from_fit:fit(a.inputs,a.out/'fit')
 report(a)
