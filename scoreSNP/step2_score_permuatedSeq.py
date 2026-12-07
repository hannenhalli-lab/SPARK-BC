from __future__ import absolute_import
from __future__ import division
from __future__ import print_function

import numpy as np
import keras
import tensorflow as tf
from keras.models import Sequential
from keras.layers import Dense, LSTM, Dropout, Bidirectional, LeakyReLU, BatchNormalization
from keras.layers import Convolution1D, MaxPooling1D
from keras.layers.core import Flatten
from keras.layers.embeddings import Embedding
from keras.callbacks import ModelCheckpoint, EarlyStopping
from keras import regularizers
from keras.regularizers import L1L2
from keras import optimizers
from sklearn import metrics

from keras.constraints import max_norm,MinMaxNorm,NonNeg
np.random.seed(12345)

# loading the input sequence vector and labels for the testing sets
import sys

bin = sys.argv[1]

print("Num GPUs Available: ", len(tf.config.list_physical_devices('GPU')))
tf.debugging.set_log_device_placement(True)



acgt2vec = {'A': [1, 0, 0, 0],
            'C': [0, 1, 0, 0],
            'G': [0, 0, 1, 0],
            'T': [0, 0, 0, 1],
            'N': [0, 0, 0, 0]}

allWindows_permut = [] ### vector of sequence
#y = []

folder = "/path/to/DLinput/data/"

prefix = "1Kgenomes_phase3_commonSNPs.allAtlAlles.slidingWindow_2KB_OverlapSNP.DLinput"
file = folder + prefix + ".bin_" + bin

with open(file) as IN:
    for line in IN:
        seq1 = line.rstrip().split("\t")[0]   
        
        ntVecMat1 = []
        for nt in seq1:
            ntVec = acgt2vec[nt]
            ntVecMat1.append(ntVec)
        
            
        allWindows_permut.append(ntVecMat1)
        
        
        
X_permute = np.array(allWindows_permut)
print(X_permute.shape)

from keras import backend as K

def recall_m(y_true, y_pred):
        true_positives = K.sum(K.round(K.clip(y_true * y_pred, 0, 1)))
        possible_positives = K.sum(K.round(K.clip(y_true, 0, 1)))
        recall = true_positives / (possible_positives + K.epsilon())
        return recall

def precision_m(y_true, y_pred):
        true_positives = K.sum(K.round(K.clip(y_true * y_pred, 0, 1)))
        predicted_positives = K.sum(K.round(K.clip(y_pred, 0, 1)))
        precision = true_positives / (predicted_positives + K.epsilon())
        return precision

def f1_m(y_true, y_pred):
    precision = precision_m(y_true, y_pred)
    recall = recall_m(y_true, y_pred)
    return 2*((precision*recall)/(precision+recall+K.epsilon()))
    

# building the model CS16, replace X_train_CS16 with 1000

strategy = tf.distribute.MirroredStrategy()
print('Number of devices: {}'.format(strategy.num_replicas_in_sync))

# Open a strategy scope.
with strategy.scope():

	model = Sequential()
	
	input_shape = (X_permute.shape[1], 4)
	inputs = tf.keras.Input(shape=input_shape)
	
	x = tf.keras.layers.Convolution1D(320, 8, activation = "relu", kernel_regularizer=L1L2(l1=1e-8, l2=5e-7), kernel_constraint=max_norm(1))(inputs)
	x = tf.keras.layers.Dropout(0.2)(x)
	x = tf.keras.layers.MaxPooling1D(4, 4)(x)
	
	x = tf.keras.layers.Convolution1D(320, 8, activation = "relu", kernel_regularizer=L1L2(l1=1e-8, l2=5e-7), kernel_constraint=max_norm(1))(x)
	x = tf.keras.layers.Dropout(0.5)(x)
	x = tf.keras.layers.MaxPooling1D(4, 4)(x)
	
	
	x = tf.keras.layers.Convolution1D(240, 4, activation = "relu",kernel_regularizer=L1L2(l1=1e-8, l2=5e-7), kernel_constraint=max_norm(0.9))(x)
	x = tf.keras.layers.Dropout(0.2)(x)
	x = tf.keras.layers.MaxPooling1D(2, 2)(x)
	
	
	x = tf.keras.layers.Convolution1D(240, 4, activation = "relu", kernel_regularizer=L1L2(l1=1e-8, l2=5e-7),kernel_constraint=max_norm(1))(x)
	
	x = tf.keras.layers.Dropout(0.2)(x)
	x = tf.keras.layers.MaxPooling1D(2,2)(x)
	
	
	x = tf.keras.layers.Convolution1D(320, 4, activation = "relu", kernel_regularizer=L1L2(l1=1e-8, l2=5e-7),kernel_constraint=max_norm(1))(x)
	
	x = tf.keras.layers.Dropout(0.2)(x)
	x = tf.keras.layers.MaxPooling1D(2,2)(x)
	
	
	# MultiHeadAttention layer
	attention_layer = tf.keras.layers.MultiHeadAttention(num_heads=4, key_dim=256)
	
	x = tf.reshape(x, (-1, 12, 320))
	x = BatchNormalization()(x)
	x = attention_layer(x, x, x)
	
	x = tf.keras.layers.Flatten()(x)  
	
	x = tf.keras.layers.Dense(180, activation='relu', kernel_regularizer=L1L2(l1=1e-8, l2=5e-7),kernel_constraint=max_norm(1))(x)
	
	
	outputs = tf.keras.layers.Dense(1, activation='sigmoid',kernel_regularizer=L1L2(l1=1e-8, l2=5e-7),kernel_constraint=max_norm(1))(x)
	
	# Create the model
	model = tf.keras.Model(inputs=inputs, outputs=outputs)
	# compile the model
	
	model.compile(optimizer=tf.keras.optimizers.Adam(learning_rate=1.e-5),
	                    loss='binary_crossentropy', 
	                    metrics=[f1_m, precision_m, recall_m, 'acc'])
	print(model.summary())
	



model_enh="./HMEC_E119_DNase.narrowPeak.overlapH3K27ac.merged100bp.center2KB.4heads.largerValid.weights.hdf5"
model.load_weights(model_enh)
y_brain_pred = model.predict(X_permute, verbose=1)


#outPath = "/data/lis11/CS23/"
output = folder + prefix + ".bin_" + bin + ".slidingWindow2KBOverlapSNP.DLscore"
with open(output, 'w') as OUT:
    
    for i in range(len(y_brain_pred)):
        OUT.write(str(y_brain_pred[i]) + "\n")
