# -*- coding: utf-8 -*-
"""
Created on Fri Sep 29 15:47:03 2023. Zero version on Oct 4 2024
Majour rewrite on Jan 20 2023. Version 0.0.1 on Jan 29 2024
Changed implementation of stacks. Version 0.0.2 on Mar 02 2024
"""
import numpy as np
from numpy.linalg import inv
from scipy.stats import unitary_group

##########
#auxilliary functions

def check_phase_factor(factor,tol=1e-8):
    assert isinstance(factor,complex), "Please use complex numbers for phase factors"
    assert (np.abs(np.abs(factor)-1.0)<tol), "This is not a phase factor!"
    
def check_unitary(U,tol=1e-8,stop=True):
    no=np.linalg.norm(U.conj().T@U - np.identity(U.shape[0]))
    if(stop):
        assert( no<tol), "The matrix is not unitary: norm: "+str(no)
    return(no)

#merges two scattering matrices in the stack
def merge(U,S): #U,S - square unitary matrices of the same even dimesion Does not check for this!    
    N=S.shape[0]
    s12=S[0:N//2,N//2:]
    s22=S[N//2:,N//2:]
    s11=S[0:N//2,0:N//2]
    s21=S[N//2:,0:N//2]
    #N=S.shape[0]
    u12=U[0:N//2,N//2:]
    u22=U[N//2:,N//2:]
    u11=U[0:N//2,0:N//2]
    u21=U[N//2:,0:N//2]
    #inverting matrices
    one=np.identity(N//2,dtype=complex)
    Z=np.linalg.inv(one-u22@s11)
    Y=np.linalg.inv(one-s11@u22)
    r11=u11+u12@Y@s11@u21
    r12=u12@Y@s12
    r22=s22+s21@Z@u22@s12
    r21=s21@Z@u21
    return(np.block([[r11,r12],[r21,r22]]))

#transfer matrix from unitary    
def T_from_U(S):
    N=S.shape[0]
    s12=S[0:N//2,N//2:]
    s22=S[N//2:,N//2:]
    s11=S[0:N//2,0:N//2]
    s21=S[N//2:,0:N//2]
    t22=np.linalg.inv(s21)
    t21=-t22@s22
    t12=s11@t22
    t11=s12+s11@t21
    return(np.block([[t11,t12],[t21,t22]]))

#unitary from transfer matrix
def U_from_T(T):
    N=T.shape[0]
    t12=T[0:N//2,N//2:]
    t22=T[N//2:,N//2:]
    t11=T[0:N//2,0:N//2]
    t21=T[N//2:,0:N//2]
    s21=np.linalg.inv(t22)
    s11=t12@s21
    s22=-s21@t21
    s12=t11-s11@t21
    return(np.block([[s11,s12],[s21,s22]]))    
    
##########    
#various matrix generating functions

#-- one-channel time-reversable scatterer
def one_channel_scatterer(transmission, phase_left=0, phase_right=0):
    t=1j*np.sqrt(transmission)*np.exp(1j*(phase_left+phase_right)/2)
    rL=np.sqrt(1-transmission)*np.exp(1j*phase_left)
    rR=np.sqrt(1-transmission)*np.exp(1j*phase_right)
    return(np.matrix([[rL,t],[t,rR]]))    
#-- symmetric beam 3-splitter
def symmetric_3_splitter (refl):
    if(refl<1.0/9.0):
        r=1.0/9
    else:
        r=refl
    chi=np.arccos((9*r-5)/4)
    e=np.exp(1j*chi)
    a=(1+2*e)/3
    b=(1-e)/3
    return(np.matrix([[a,b,b],[b,a,b],[b,b,a]]))
#-- reflectionless beam 3-splitter:no reflection at 0
    def reflectionless_3_splitter():
        a=1/2
        b=1/np.sqrt(2)
        return(np.matrix([[0,b,b],[b,-a,a],[b,a,-a]]))

#-- random unitary matrix, no time-reversal
def random_unitary_matrix(dim):
    return(unitary_group.rvs(dim))
#-- random unitary matrix, time-reversable
def random_symmetric_unitary_matrix(dim):
    M=unitary_group.rvs(dim)
    return(M@M.transpose())
#-- ideal transmission for a block matrix NxN optional liste -optional list of phase factors of lenght N
def ideal_transmission(N, liste=None):
    if(liste):
        li=liste
    else:
        li=[1.0+0j]*N
    M=np.zeros((N,N),dtype=np.cdouble)
    for i in range(N):
        check_phase_factor(li[i])
        M[i,N-1-i]=li[i]
    return(M)
#-- a scatteter from a list of transmission eigenvalues    
def from_transmission_list (transmission_list, random=False):
    N=2*len(transmission_list)
    M=np.zeros((N,N),dtype=np.cdouble)
    for i in range(N//2):
        T=transmission_list[i]
        k=N-1-i
        M[i,i]=np.sqrt(1-T)
        M[k,k]=np.sqrt(1-T)
        M[i,k]=np.sqrt(T)*1j
        M[k,i]=np.sqrt(T)*1j
    if(random):
         transform=np.block([[random_unitary_matrix(N//2),np.zeros((N//2,N//2),dtype=np.cdouble)],[np.zeros((N//2,N//2),dtype=np.cdouble),random_unitary_matrix(N//2)]])
         M=transform@M@transform.T
    return(M)
############
#The stack class: list 2N x 2N unitary matrices stacked as transfermatrices

class Stack:
    def __init__(self,dimension,host,stackname):
        assert(dimension%2==0), "Error! Can't make a stack of odd dimension"
        self.dim=dimension
        self.host=host
        #self.T = (1+0j)*np.identity(self.dim)
        self.S = U_from_T((1+0j)*np.identity(self.dim)) #ideal scattering
        self.scatterers={}
        self.smatlist=[]
        self.numscat=0
        self.vies=False
        self.myname=stackname
    #-- adds a scatterer to the stack
    def add_one(self,name,M):
        #checks if adding a matrix
        assert ((len(M.shape)==2) and (M.shape[0]==M.shape[1])), "Error! you are not adding a matrix under name "+name
        assert ( M.shape[0]==self.dim), "Error! Matrix dimension does not fit the stack!"
        #checks if the name is used
        assert (not name in self.scatterers.keys()),"Error! The name "+name+" has been already used"
        self.scatterers[name]=self.numscat
        self.numscat+=1
        #self.tranmatlist.append(T_from_U(M))
        self.smatlist.append(M)
        self.vies=True
        self.host.vies_scatt=True
    #-- adds a list of scatterers to the stack. List item: ['name', matrix]
    def add_list(self,scatterer_list):
        for s in scatterer_list:
            self.add_one(s[0],s[1])
    #-- recomputes the stack
    def recompute(self): #not efficient for long stacks
        self.S= U_from_T((1+0j)*np.identity(self.dim))
        for s in self.smatlist:
            self.S = merge(s,self.S)
        #self.S=U_from_T(self.T)
        #check_unitary(self.S)
        self.host.change_scatterer(self.myname,self.S)
        self.vies=False
        #print("Stack recomputed!")
    #-- modify the scatterer
    def change_scatterer(self,name,M):
        #checks if the scatterer exists
        assert (name in self.scatterers.keys()),"Error! The scatterer "+name+" does not exist."
        #gets location of the scatterer
        scat_id=self.scatterers[name]
        #checks if the matrix has the same shape.
        assert ((len(M.shape)==2) and (M.shape[0]==M.shape[1])), "Error! you are not adding a matrix under name "+name       
        assert (M.shape[0]==self.dim), "Error! wrong dimension of the matrix!"
        #puts the new matrix into the proper place
        self.smatlist[scat_id]=M
        #sets dirty flag
        self.vies=True
        self.host.vies_scatt=True        
#End of the stack class        

#########
#-- main underlying class 

class GeneralScatteringSetup:
    #--------initialization
    def __init__(self):
        self.dimension=0 #total number of channels
        self.autonamecounter=0
        self.scatterers={} #info about scatterers: name->offset,dimension
        self.autonamecounter=0 #used for autonaming of the scatterers
        self.connections=[] #info about the connections: int id->phasefactor, id out, id in
        self.ins={} #info about incoming channels: int id -> ['c', int id connection] or [t, int id terminal]
        self.outs={} #info about outgoing channels:
        self.interminal_dic={} #name->int id
        self.interminals=[] #list of lists: [ channels involved]
        self.outterminal_dic={} #name->int id
        self.outterminals=[] #list of lists: [ channels involved]
        
    #----returns the integer id of the ith channel in the scatterer name
    def nummer(self,name,i):
        assert (name in self.scatterers), "Error! No scatterer named "+name
        offset,size=self.scatterers[name]
        assert (i<size), "Error! index "+str(i)+" is bigger than the dimension of scatterer "+name
        return(offset+i)
    #---reverse: returns the name of the scatterer + channel
    def reverse_nummer(self,channelid):
        assert (channelid <self.dimension), "Error! channel id is bigger than dimension"
        #iterates over the dictionary. The insertion order is preserved?
        for naam in self.scatterers.keys():
            offset,size=self.scatterers[naam]
            if(offset+size>channelid):
                return(naam,channelid-offset)
    #---adds a scatterer with name, M - unitary matrix
    def add_one(self,name,M): 
        #checks if adding a matrix
        assert ((len(M.shape)==2) and (M.shape[0]==M.shape[1])), "Error! you are not adding a matrix under name "+name
        if(name=='auto'): #use auto name for this scatterer
            naam="Scatterer "+str(self.autonamecounter)
            self.autonamecounter+=1
        else:
            naam=name
        #checks if the name is used
        assert (not naam in self.scatterers.keys()),"Error! The name "+naam+" has been already used"
        N=M.shape[0]
        self.scatterers[naam]=[self.dimension,N]
           #if this is the first scatterer
        if(self.dimension==0):
            self.Matrix=M.copy()
            self.dimension=N
        else:
            self.Matrix=np.block([[self.Matrix,np.zeros((self.dimension,N))],[np.zeros((N,self.dimension)),M.copy()]])
            self.dimension+=N
 
    #---adds a list of scatterers. An element of the list is a list [name, matrix]        
    def add_list(self,scatterer_list): 
        #adds a list of scatterers
        for item in scatterer_list:
            self.add_one(*item)        
    #---connects an outchannel to inchannel
    def c_connect(self, name1, outchannel, name2, inchannel, phasefactor): 
        out=self.nummer(name1,outchannel)
        inn=self.nummer(name2,inchannel)
        #checks if channels have been already wired
        assert (self.outs.get(out)==None),"Error! Out-channel "+str(outchannel)+" of scatterer "+name1+" is already wired"
        assert (self.ins.get(inn)==None),"Error! In-channel "+str(outchannel)+" of scatterer "+name2+" is already wired"
        numcon=len(self.connections)
        check_phase_factor(phasefactor)
        self.connections.append([phasefactor, out, inn])
        self.outs[out]=('c',numcon)
        self.ins[inn]=('c',numcon)
    #---adds a terminal, and, optionally, adds the channels
    def add_c_terminal(self,  sort, name,liste = None):
        #sort can be in or out
        assert (sort=='in' or sort=='out'), "Error! Wrong sort of the terminal"
        if(sort=='in'):
            di=self.interminal_dic
            li=self.interminals
            dich=self.ins
        else:
            di=self.outterminal_dic
            li=self.outterminals
            dich=self.outs
        assert ( di.get(name)==None), "Error! Terminal name already used."
        numterm=len(di)
        di[name]=numterm
        li.append([])
        if(liste):
            for item in liste:                
                li[numterm].append(self.nummer(*item))
                dich[self.nummer(*item)]=('t',numterm)
    #---adds a channel to a c-terminal     
    def add_to_c_terminal(self,sort,terminal,name,channel):
        assert (sort=='in' or sort=='out'), "Error! Wrong sort of the terminal"
        if(sort=='in'):
            dit=self.interminal_dic
            lit=self.interminals
            dich=self.ins
        else:
            dit=self.outterminal_dic
            lit=self.outterminals
            dich=self.outs
        assert ( not dit.get(terminal)==None), "Error! Terminal does not exist."
        ide=dit[terminal]
        channelid=self.nummer(name,channel)
        assert (dich.get(channelid)==None), "Error! Channel "+name+" "+str(channel)+" is already wired"
        dich[channelid]=('t',ide)
        #print('Hallo',dich) that was a debug
        lit[ide].append(channelid)
    #finishes building of the setup: checks setup, finalizes building, computes the scattering matrix
    def finish_build(self): 
        #checks if all the inchannels are wired
        if (not len(self.ins)==self.dimension):
            print("Not all in-channels are wired. List of unassigned channels:")
            missed=list(set(range(self.dimension)).difference(set(self.ins.keys())))
            for m in missed:
                print(self.reverse_nummer(m))
            return(None)
        #checks if all outchannels are wired
        if (not len(self.outs)==self.dimension):
            print("Not all in-channels are wired. List of unassigned channels:")
            missed=list(set(range(self.dimension)).difference(set(self.outs.keys())))
            for m in missed:
                print(self.reverse_nummer(m))
            return(None)
        #now we can start building...
        #lists of out and in channels in all terminals. Change 22-1-2024 self prefix
        self.out_terms= np.array([j for i in self.outterminals for j in i])
        self.in_terms= np.array([j for i in self.interminals for j in i]) 
        #we also need to count the number of channels in each terminal
        #first outterminals
        offset=0
        self.countoutterms=[]
        for i in range(len(self.outterminals)):
            size=len(self.outterminals[i])
            self.countoutterms.append((offset,size))
            offset+=size
        #then interminals
        offset=0
        self.countinterms=[]
        for i in range(len(self.interminals)):
            size=len(self.interminals[i])
            self.countinterms.append((offset,size))
            offset+=size
        #lists of connected channels and phasefactors
        Dinv=[]
        self.out_cons=[] #change 22-01-2024 self prefix
        self.in_cons=[]
        for item in self.connections:
            Dinv.append(1.0/item[0])
            self.out_cons.append(item[1])
            self.in_cons.append(item[2])
        #now it's time to set the flag 
        self.has_connections=(len(self.out_cons)>0)
        if (self.has_connections):
            self.out_cons=np.array(self.out_cons)
            self.in_cons=np.array(self.in_cons)
            self.Dinv=np.diag(np.array(Dinv))
        #sets the blocks of the main matrix 
        self.set_blocks()
        if (not self.has_connections):
            self.ScatMatrix=self.U  #enough to set it once
        self.recompute()
 #-------------------------------       
    #--sets the blocks of the main matrix
    def set_blocks(self):
        self.U=self.Matrix[self.out_terms[:, np.newaxis], self.in_terms]
        if (self.has_connections):
            self.V=self.Matrix[self.out_cons[:,np.newaxis],self.in_cons]
            self.W=self.Matrix[self.out_terms[:,np.newaxis],self.in_cons]
            self.Wp=self.Matrix[self.out_cons[:,np.newaxis],self.in_terms]
        self.vies_scatt=False #the setup is rewired anew
    #---recomputes the matrix: call after changes
    def recompute(self):
        #we need to recompute the stacks here
        if(self.has_connections):
            self.ScatMatrix = self.U  +(self.W)@(inv(self.Dinv-self.V))@(self.Wp)
        self.vies_conn=False #the scattmatrix is recomputed
#----Changing functions
    #---changes the phase factor    
    def change_phase_factor(self, sort, name, channel, newfactor):
        assert (sort=='in' or sort=='out'), "Error! Wrong sort of the terminal"
        if(sort=='in'):
            dich=self.ins
        else:
            dich=self.outs
        wi,connection=dich[self.nummer(name,channel)]
        if (not wi=='c'):
            print("You cannot change this phase factor!")
            return(None)
        else:
            check_phase_factor(newfactor)
            self.connections[connection][0]=newfactor
            self.Dinv[connection,connection]=1.0/newfactor
        self.vies_conn=True
    #--- changes the scatterer
    def change_scatterer(self,name,M):
        #checks if the scatterer exists
        assert (name in self.scatterers.keys()),"Error! The scatterer "+name+" does not exist."
        #gets place and dimension of the scatterer
        it=self.scatterers[name]
        place=it[0]
        dim=it[1]
        #checks if the matrix has the same shape.
        assert ((len(M.shape)==2) and (M.shape[0]==M.shape[1])), "Error! you are not adding a matrix under name "+name       
        assert (M.shape[0]==dim), "Error! wrong dimension of the matrix!"
        #puts the new matrix into the proper place
        self.Matrix[place:place+dim,place:place+dim]=M.copy()
        #sets dirty flag
        self.vies_scatt=True
 #-----One check function if the setup is dirty. Shall be called in the beginning of all physical functions
    def check_dirty(self): 
        if(self.vies_conn):
            self.recompute()
        if(self.vies_scatt):
            self.set_blocks()
            self.recompute()
 
   
    ###############    
    #--- These are functions to extract physical values from the computed scattering matrix
    #--- returns the transmatrix between the terminals
    def transmatrix(self,termA,termB):
        self.check_dirty()
        offsetA,sizeA=self.countinterms[self.interminal_dic[termA]]
        offsetB,sizeB=self.countoutterms[self.outterminal_dic[termB]]
        return np.matrix(self.ScatMatrix[offsetB:(offsetB+sizeB),offsetA:(offsetA+sizeA)])    
    def transmission_eigenvalues(self,termA,termB):
        self.check_dirty()
        t=self.transmatrix(termA, termB)
        return(np.linalg.eigvalsh(t@t.H))
    def conductance(self,termA,termB):
        self.check_dirty()
        t=self.transmatrix(termA, termB)
        return(np.real(np.trace(t@t.H)))
    def split_scatt_matrix(self):
        self.split_matrix={}
        for i in range(len(self.outterminals)):
            for j in range(len(self.interminals)):
                offsetA,sizeA=self.countinterms[j]
                offsetB,sizeB=self.countoutterms[i]    
                self.split_matrix[(i,j)] = np.matrix(self.ScatMatrix[offsetB:(offsetB+sizeB),offsetA:(offsetA+sizeA)])
    def noise2term(self,termA,termB):
        self.check_dirty()
        check_unitary(self.ScatMatrix) #sedub
        t=self.transmatrix(termA, termB)
        T=t.H@t
        c=np.real(np.trace(T))
        enoise=np.real(np.trace(T - T@T))
        return(c,enoise)
    #computes noise tensors        
    def noises(self): 
        #the noises in the multiterminal system are defined by the conductance matrix and a 4-tensor.
        #this function just outputs everything.
        #works with the split the scattering matrix - s 
        self.split_scatt_matrix()
        #conductance matrix
        cond=np.zeros((len(self.outterminals),len(self.interminals)))
        for i in range(len(self.outterminals)):
            for j in range(len(self.interminals)):
                cond[i,j]=np.real(np.trace(self.split_matrix[(i,j)].H@self.split_matrix[(i,j)]))
                if(i==j):
                    cond[i,j]-=self.countinterms[i][1]
        noise_tensor=np.zeros((len(self.outterminals),len(self.interminals),len(self.outterminals),len(self.interminals)))
        for i in range(len(self.outterminals)):
            for j in range(len(self.outterminals)):
                for i in range(len(self.interminals)):
                    for k in range(len(self.interminals)):
                        for l in range(len(self.interminals)):
                            noise_tensor[i,j,k,l] = np.real(np.trace(self.split_matrix[(i,l)].H@self.split_matrix[(i,k)]@self.split_matrix[(j,k)].H@self.split_matrix[(j,l)]))
        return(cond,noise_tensor) 
# end of General Setup class        
#########
#--- this is the main class for users
#########
class ScatteringSetup(GeneralScatteringSetup):
    #this makes terminals with the same number of incoming and outgoing channels
    def add_terminal(self,name,liste=None):
        self.add_c_terminal('in',name,liste=liste)
        self.add_c_terminal('out',name,liste=liste)        
    #this adds to a terminal both outgoing and incoming channel (or channels)
    def add_to_terminal(self,tname,name,channel):
        self.add_to_c_terminal('in',tname,name,channel)
        self.add_to_c_terminal('out',tname,name,channel)
    def connect_half_to_terminal(self,tname,name,half):
        assert(half=='left' or half=='right'), "Error! unknown half"
        dim=self.scatterers[name][1]
        if(half=='left'):
            channels=range(dim//2)
        else:
            channels=range(dim//2,dim)
        for cha in channels:
            self.add_to_terminal(tname,name,cha)
            
    #this connects two channels using two phase factors
    def connect(self,name1,channel1,outphasefactor,name2,channel2,inphasefactor):
        self.c_connect(name1, channel1, name2, channel2, outphasefactor)
        self.c_connect(name2,channel2,name1,channel1,inphasefactor)
    #this adds a stack
    def add_stack(self,name,dimension):
        if (not hasattr(self,'stacks')):
            self.stacks={}
        assert (not name in self.stacks.keys()), "Error! The stack with this name exists"
        self.stacks[name]=Stack(dimension,self,name) #creating the stack
        #now we have to add the scatterer
        self.add_one(name,self.stacks[name].S)
    #this adds the scatterer to the stack
    def add_scatterer_to_stack(self,stack_name,scat_name,M):
        assert (stack_name in self.stacks.keys()), "Error! No stack with this name."
        self.stacks[stack_name].add_one(scat_name,M)
        
    #this changes a scatterer in a stack
    def change_scatterer_in_stack(self,stack_name,scat_name,M):
        assert (stack_name in self.stacks.keys()), "Error! No stack with this name."
        self.stacks[stack_name].change_scatterer(scat_name,M)
        
    #and we need to redefine set_blocks to account for the stacks
    def set_blocks(self):
        if hasattr(self,'stacks'):
            for sta in self.stacks.values():
                if(sta.vies):
                    sta.recompute()   
        self.U=self.Matrix[self.out_terms[:, np.newaxis], self.in_terms]
        if (self.has_connections):
            self.V=self.Matrix[self.out_cons[:,np.newaxis],self.in_cons]
            self.W=self.Matrix[self.out_terms[:,np.newaxis],self.in_cons]
            self.Wp=self.Matrix[self.out_cons[:,np.newaxis],self.in_terms]
        else:
            self.ScatMatrix=self.U
        self.vies_scatt=False #the setup is rewired anew


            
        
#jan 29 2024
#mar 2 2024