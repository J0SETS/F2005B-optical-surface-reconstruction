import numpy as np
import cadquery as cq

def extraer(archivo, paso=2., tolerancia=0.01, salida='vidrio.npz', indices=(2,3,4), area_min=100000.):
    if paso<=0 or tolerancia<=0: raise ValueError('Paso y tolerancia deben ser positivos')
    shells=cq.importers.importStep(str(archivo)).val().Shells()
    rng=np.random.default_rng(42)
    datos={}; PP=[]; NN=[]; GG=[]; FF=[]
    for k in indices:
        s=shells[k]; caras=s.Faces(); print(f'Shell {k}: {len(caras)} caras, area {s.Area():.1f}')
        for i,f in enumerate(caras):
            if f.Area()<area_min: continue
            v,t=f.tessellate(tolerancia,0.1)
            tri=np.asarray([p.toTuple() for p in v])[np.asarray(t,dtype=int)]
            cross=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]); a=np.linalg.norm(cross,axis=1)/2
            if a.sum()<=0: continue
            n=max(1,int(np.ceil(a.sum()/paso**2)))
            ix=rng.choice(len(a),n,p=a/a.sum()); q=tri[ix]
            u=np.sqrt(rng.random(n))[:,None]; w=rng.random((n,1))
            P=(1-u)*q[:,0]+u*(1-w)*q[:,1]+u*w*q[:,2]
            N=cross[ix]/(2*a[ix,None]); ref=np.asarray(f.normalAt(cq.Vector(*P[0])).toTuple())
            if N[0]@ref<0: N=-N
            # Normales aproximadas de la triangulacion, no proyeccion exacta CAD.
            datos[f'shell_{k}_cara_{i}']=P
            PP.append(P); NN.append(N); GG.append(np.full(n,k)); FF.append(np.full(n,i))
        print('Caras principales:', [i for i,f in enumerate(caras) if f.Area()>=area_min])
    if not PP: raise ValueError('No se encontraron caras con el area solicitada')
    P=np.concatenate(PP); N=np.concatenate(NN); G=np.concatenate(GG); F=np.concatenate(FF)
    datos.update(puntos=P,normales=N,shell=G,cara=F,unidad='mm')
    for k in indices: datos[f'shell_{k}']=P[G==k]
    np.savez_compressed(salida,**datos)
    return datos

def visualizar(datos, max_puntos=15000):
    import matplotlib.pyplot as plt
    fig=plt.figure(); ax=fig.add_subplot(111,projection='3d')
    for k in np.unique(datos['shell']):
        p=datos['puntos'][datos['shell']==k]; p=p[::max(1,int(np.ceil(len(p)/max_puntos)))]; ax.scatter(*p.T,s=1,label=f'Shell {k}')
    ax.set(xlabel='X [mm]',ylabel='Y [mm]',zlabel='Z [mm]'); ax.set_box_aspect(np.ptp(datos['puntos'],axis=0)); ax.legend(); plt.show()
