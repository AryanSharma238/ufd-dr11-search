"""GitHub Actions worker: usage cloud_job.py job njobs nproc. Takes a contiguous slice of todo.json (keeps
neighbouring tiles together to share downloads) and runs search.py logic with live downloads."""
import sys,json,os,subprocess
job,nj,npr=map(int,sys.argv[1:4])
todo=json.load(open("run2/dr11/todo.json")); k=-(-len(todo)//nj); mine=todo[job*k:(job+1)*k]
json.dump(mine,open("run2/dr11/order.json","w")); print("job",job,"tiles",len(mine),flush=True)
ps=[subprocess.Popen([sys.executable,"-W","ignore","run2/dr11/v5/search.py",str(i),str(npr)],env=dict(os.environ,LIVE="1",UFD_CACHE=f"/tmp/cache{i}")) for i in range(npr)]
print("exit codes",[p.wait() for p in ps])
