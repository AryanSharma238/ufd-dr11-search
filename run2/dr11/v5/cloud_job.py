"""usage: cloud_job.py job njobs nproc. Remaining tiles = todo.json minus results/*.json with status ok/no data.
Interleaved blocks of 4 neighbouring tiles per job (shares downloads, spreads sky)."""
import sys,json,os,glob,subprocess
RES=os.environ.get("RESULTS","results"); TODO=os.environ.get("TODO","run2/dr11/todo.json")
job,nj,npr=map(int,sys.argv[1:4])
done=set()
for p in glob.glob(RES+"/tiles/*.json")+glob.glob("run2/dr11/v5/search/*.json"):
    try:
        if json.load(open(p)).get("status") in ("ok","no data"): done.add(int(os.path.basename(p)[:-5]))
    except Exception: pass
for p in glob.glob("run2/dr11/v5/search/*.json"):          # retry server failures
    if json.load(open(p)).get("status","").startswith("error"): os.remove(p)
todo=[t for t in json.load(open(TODO)) if t not in done]
sys.path.insert(0,"run2/dr11"); sys.path.insert(0,"ufd2")
import sweep, collections
g=collections.OrderedDict()
for t in todo: g.setdefault(sweep.cells(t)[0],[]).append(t)
blocks=list(g.values()); mine=[t for b in blocks[job::nj] for t in b]
json.dump(mine,open("run2/dr11/order.json","w")); print("job",job,"remaining overall",len(todo),"mine",len(mine),flush=True)
ps=[subprocess.Popen([sys.executable,"-W","ignore","run2/dr11/v5/search.py",str(i),str(npr)],env=dict(os.environ,LIVE="1",UFD_CACHE=f"/tmp/cache{i}")) for i in range(npr)]
import signal,time
def stop(*a):
    for p in ps: p.terminate()
    time.sleep(5)
    for p in ps: p.kill()
    sys.exit(0)
signal.signal(signal.SIGTERM,stop)
print("exit codes",[p.wait() for p in ps])
