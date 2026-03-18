import numpy as np
from numpy.linalg import matrix_rank as rank
import linecache as lc

def setup(d, p):
    c0 = np.matrix(lc.getline('c.txt', (d-1)*4 + p))
    c = np.squeeze(np.asarray(c0))
    b0 = np.matrix(lc.getline('b.txt', (d-1)*4 + p))
    b = np.squeeze(np.asarray(b0))
    
    A = np.zeros((10, np.size(c)))
    for i in range(10):
        A[i] = np.matrix(lc.getline('a.txt', (d-1)*40 + (p-1)*10 + 1 + i))
    
    return A, b, c


def ASP1(A, b, c):
    
    print('c = ', c)
    print('A = ', A.astype(int))
    print('b = ', b)
    
    m, n = np.shape(A)
    if (rank(A) != m):
        print('[ASP1] Error: rank(A) != m')
        return -1
    if (np.any(b < 0)):
        print('[ASP1] Error: b té elements negatius')
        return -1
    # (1)
    print('[ASP1] Inici ASP1.')
    print('[ASP1]   Fase I')
    fase = False
    A1 = np.block([A, np.identity(m)])
    cb = np.ones(m)
    cn = np.zeros(n)
    vb = np.arange(n+1,n+m+1)
    vnb = np.arange(1,n+1)
    Binv = np.identity(m)
    xb = b.copy()
    z = np.sum(b)
    An = A.copy()
    iteration = 1

    while(True):
        # (2)
        lambda1 = cb @ Binv
        r = cn - lambda1 @ An
        r = np.reshape(r, (np.size(vnb), 1))
        if (np.any(r < 0)):
            aux = np.asarray(np.where(r < 0)).T[:,0]
            for i in range(np.size(aux)):
                aux[i] = vnb[aux[i]]
                
            q = np.min(aux)
            q_i = np.where(vnb == q)[0][0]

            # (3)
            db = -Binv @ A1[:,q-1]
            if (fase and np.all(db >= 0)):
                print('[ASP1]     Iteració    {} : Problema il·limitat.'.format(iteration))
                return 3    # ilimitado
            # (4)
            aux1 = np.array([])
            aux2 = np.array([])
            for i in range(m):
                if db[i] < 0:
                    aux1 = np.append(aux1, -(xb[i])/(db[i]))
                    aux2 = np.append(aux2, i)
            theta = aux1.min()

            aux3 = np.asarray(np.where(aux1 == theta))
            aux4 = aux3.copy()

            for i in range(np.size(aux3)):
                aux3[i] = aux2[aux3[i]]
                aux4[i] = vb[aux3[i]]

            Bp = np.min(aux4)
            p = int(aux3[np.argmin(aux4)]) + 1

            # (5)
            xb = xb + np.reshape(theta*db, (1, m))
            xb = np.squeeze(np.asarray(xb))
            xb[p-1] = theta
            z = z + theta*r[q_i]
            
            eta = np.zeros(m)
            H = np.identity(m)
            for i in range(m):
                if i != p-1:
                    eta[i] = -(db[i])/(db[p-1])
                else:
                    eta[i] = -1/(db[p-1])
            H[:,p-1] = eta
            Binv = H @ Binv
            
            vb[p-1], vnb[q_i] = vnb[q_i], vb[p-1]
            cb[p-1], cn[q_i] = cn[q_i], cb[p-1]
            An[:,q_i] = A1[:,vnb[q_i]-1]

            print('[ASP1]     Iteració    {:>2} : q =   {:>2}, rq =  {:>9.3f}, B(p) =  {:>2}, theta*=   {:>8.3f}, z =  {:>8.3f}'.format(iteration, q, float(r[q_i]), Bp, theta, float(z)))

        else:
            if (fase):
                print('[ASP1]     Iteració    {} : Solució òptima trobada.'.format(iteration))
                print('[ASP1] Fi ASP1')
                print('')
                print('VB* = ', vb)
                print('xb* = ', np.round(xb, 4))
                print('VNB* = ', vnb)
                np.set_printoptions(formatter={'float': "{0:0.4f}".format})
                print('r* = ', np.squeeze(np.asarray(r.T)))
                print('z* = ', float(np.round(z, 4)))
                return 1 # solución óptima
            else:
                if (z > 1e-6):
                    print('[ASP1]     Iteració    {} : Problema infactible.'.format(iteration))
                    return 2    # infactible
                print('[ASP1]     Iteració    {} : Solució bàsica factible trobada.'.format(iteration))
                print('[ASP1]   Fase II')
                
                fase = True
                vnb = vnb[vnb <= n]

                A1 = A.copy()
                An = np.zeros((m,n-m))
                for i in range(n-m):
                    An[:,i] = A1[:,vnb[i]-1]
                for i in range(m):
                    cb[i] = c[vb[i]-1]
                for i in range(n-m):
                    cn[i] = c[vnb[i]-1]
                cn = np.resize(cn, n-m)
                z = cb @ xb
                
        iteration = iteration + 1
                
dades = 28
problema = 4

A, b, c = setup(dades, problema)

ASP1(A, b, c)