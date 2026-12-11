import numpy as np
CLASSES=['hard', 'neutral', 'soft', 'linkedSoft', 'linkedHard']

def impute(x,median):
 a=x.reshape(len(x),-1).copy();bad=~np.isfinite(a);a[bad]=np.broadcast_to(median,a.shape)[bad];return a.reshape(x.shape)


def standardize(x,mean,std):return (x-mean)/(std+1e-6)


def model_architecture():
 # Exactly the installed diploSHIC architecture, without its data loading/scaling.
 from keras import Model
 from keras.layers import Input,Conv2D,MaxPooling2D,Dropout,Flatten,Dense,concatenate
 a=Input((12,11,1));h=Conv2D(128,3,activation='relu',padding='same',name='conv1_1')(a);h=Conv2D(64,3,activation='relu',padding='same',name='conv1_2')(h);h=MaxPooling2D(pool_size=3,padding='same',name='pool1')(h);h=Dropout(.15,name='drop1')(h);h=Flatten(name='flaten1')(h)
 b=Conv2D(128,2,activation='relu',dilation_rate=[1,3],padding='same',name='dconv1_1')(a);b=Conv2D(64,2,activation='relu',dilation_rate=[1,3],padding='same',name='dconv1_2')(b);b=MaxPooling2D(pool_size=2,padding='same',name='dpool1')(b);b=Dropout(.15,name='ddrop1')(b);b=Flatten(name='dflaten1')(b)
 c=Conv2D(128,2,activation='relu',dilation_rate=[1,4],padding='same',name='dconv4_1')(a);c=Conv2D(64,2,activation='relu',dilation_rate=[1,4],padding='same',name='dconv4_2')(c);c=MaxPooling2D(pool_size=2,padding='same',name='d1pool1')(c);c=Dropout(.15,name='d1drop1')(c);c=Flatten(name='d1flaten1')(c)
 h=concatenate([h,b,c]);h=Dense(512,activation='relu',name='512dense')(h);h=Dropout(.2,name='drop7')(h);h=Dense(128,activation='relu',name='last_dense')(h);h=Dropout(.1,name='drop8')(h);z=Dense(5,activation='softmax',name='out_dense')(h)
 m=Model(a,z);m.compile(loss='categorical_crossentropy',optimizer='adam',metrics=['accuracy']);return m


def metrics(y,p):
 from sklearn.metrics import confusion_matrix,roc_auc_score,average_precision_score
 pred=p.argmax(1);cm=confusion_matrix(y,pred,labels=np.arange(5));rec=np.divide(cm.diagonal(),cm.sum(1),out=np.zeros(5,float),where=cm.sum(1)>0);prec=np.divide(cm.diagonal(),cm.sum(0),out=np.zeros(5,float),where=cm.sum(0)>0);sel=np.isin(y,[0,2]);score=p[:,0]+p[:,2]
 return dict(accuracy=float((pred==y).mean()),balanced_accuracy=float(rec.mean()),macro_precision=float(prec.mean()),recall=dict(zip(CLASSES,map(float,rec))),precision=dict(zip(CLASSES,map(float,prec))),confusion_true_rows_predicted_columns=cm.tolist(),class_order=CLASSES,neutral_to_hard=float((pred[y==1]==0).mean()),neutral_to_soft=float((pred[y==1]==2).mean()),sweep_ROC_AUC=float(roc_auc_score(sel,score)),sweep_average_precision=float(average_precision_score(sel,score)),n=len(y))
