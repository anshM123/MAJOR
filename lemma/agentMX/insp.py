import sys; sys.argv=[sys.argv[0]]+sys.argv[1:]
l0=float(sys.argv[1]); K=int(sys.argv[2])
sys.argv=[sys.argv[0],sys.argv[1],sys.argv[2],'0','0']
exec(open('/home/user/MAJOR/lemma/agentMX/fp1p_adv.py').read().split('if __name__')[0])
x=torch.tensor(np.load('fp1p_best_%.3f_%d.npy'%(l0,K)))
Us,Ws=unpack(x); l,d,e=parts(Us,Ws)
print('lhs %.4f D %.4f E %.4f'%(l.item(),d.item(),e.item()))
np.set_printoptions(precision=3,suppress=True)
for U,W in zip(Us,Ws):
    nU=U.abs().pow(2).sum().sqrt(); nW=W.abs().pow(2).sum().sqrt()
    print('U/|U|\n',(U/nU).numpy(),'\nW/|W|\n',(W/nW).numpy(), ' |U|,|W|',nU.item(),nW.item())
