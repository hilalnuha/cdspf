class CDSSSP:
    def __init__(self,adj,n):
        self.adj=adj; self.n=n
        self.stub_order=[]; self.sp={}; self.sw={}
        self.core=[]; self.cadj=[]; self.tc=[-1]*n; self.fc=[]
        self._prep()
    def _prep(self):
        n,adj=self.n,self.adj
        deg=[len(adj[v]) for v in range(n)]; rem=[False]*n
        q=collections.deque(v for v in range(n) if deg[v]<=1)
        while q:
            v=q.popleft()
            if rem[v]: continue
            rem[v]=True
            p=next(((u,w) for u,w in adj[v] if not rem[u]),None)
            if p: self.sp[v]=p[0]; self.sw[v]=p[1]; deg[p[0]]-=1
            if p and deg[p[0]]<=1 and not rem[p[0]]: q.append(p[0])
            self.stub_order.append(v)
        self.core=[v for v in range(n) if not rem[v]]
        nc=len(self.core); self.fc=self.core[:]
        for i,v in enumerate(self.core): self.tc[v]=i
        self.cadj=[[] for _ in range(nc)]
        for v in self.core:
            ci=self.tc[v]
            for u,w in adj[v]:
                if not rem[u]: self.cadj[ci].append((self.tc[u],w))
    def solve(self):
        nc=len(self.core); ops=0
        if nc==0: return [INF]*self.n,[-1]*self.n,0
        src_ci=self.tc[0]
        if src_ci<0: return [INF]*self.n,[-1]*self.n,0
        dc=[INF]*nc; dc[src_ci]=0.0
        h=[(0.0,src_ci)]; vis=set()
        while h:
            dv,u=heapq.heappop(h); ops+=1
            if u in vis or dv>dc[u]: continue
            vis.add(u)
            for v2,w in self.cadj[u]:
                ops+=1; nd=dv+w
                if nd<dc[v2]: dc[v2]=nd; heapq.heappush(h,(nd,v2))
        do=[INF]*self.n
        for ci,v in enumerate(self.core):
            if dc[ci]<INF: do[v]=dc[ci]
        for v in reversed(self.stub_order):
            p=self.sp.get(v)
            if p is not None:
                ops+=1; c=do[p]+self.sw[v]
                if c<do[v]: do[v]=c
            if do[v]<INF and p is not None:
                c2=do[v]+self.sw[v]
                if c2<do[p]: do[p]=c2
        nh=[-1]*self.n
        for v in range(self.n):
            if v==0 or do[v]==INF: continue
            best=-1; bd=INF
            for u,w in self.adj[v]:
                if do[u]<do[v]-1e-9 and do[u]<bd: bd=do[u]; best=u
            nh[v]=best
        return do,nh,ops
    @property
    def core_size(self): return len(self.core)
    @property
    def stub_count(self): return self.n-len(self.core)
