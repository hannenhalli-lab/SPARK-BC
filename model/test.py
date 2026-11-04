from __future__ import absolute_import
from __future__ import division
from __future__ import print_function

import numpy as np
import sys
import keras
import tensorflow as tf
from keras.models import Sequential
from keras.layers import Dense, LSTM, Dropout, Bidirectional, LeakyReLU, BatchNormalization, Conv2D
from keras.layers import MultiHeadAttention
from keras.layers import Convolution1D, MaxPooling1D
from keras.layers import Flatten
from keras.callbacks import ModelCheckpoint, EarlyStopping
from keras import regularizers
from keras.regularizers import L1L2
from keras import optimizers
from keras.constraints import max_norm,MinMaxNorm,NonNeg
np.random.seed(12345)


attenNstr = 4 
attenN = int(attenNstr)

print("Num GPUs Available: ", len(tf.config.list_physical_devices('GPU')))
tf.debugging.set_log_device_placement(True)

# Create some tensors
a = tf.constant([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
b = tf.constant([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
c = tf.matmul(a, b)

print(c)

### training set
# loading the input sequence vector and labels

acgt2vec = {'A': [1, 0, 0, 0],
            'C': [0, 1, 0, 0],
            'G': [0, 0, 1, 0],
            'T': [0, 0, 0, 1],
            'N': [0, 0, 0, 0]}

allWindows = [] ### vector of sequence
testLabels = []


### testing set
folder = sys.argv[1] #### /path/to/your/data/
test_input = sys.argv[2] #### HMEC_E119_DNase.narrowPeak.overlapH3K27ac.merged100bp.with10FoldCtrl.center2KB.testing.DLinput.shuffled
file = folder + test_input #### testing input, you can replace it with your file name

with open(file) as IN1:
    for line in IN1:
        seq = line.rstrip().split("\t")[0]
        label = line.rstrip().split("\t")[2]
        testLabels.append(label)
        
        ntVecMat = []
        for nt in seq:
            ntVec = acgt2vec[nt]
            ntVecMat.append(ntVec)
        allWindows.append(ntVecMat)

        
X_test_2KB = np.array(allWindows)
print(X_test_2KB.shape)

intTestLabels = [int(x) for x in testLabels]
y_2KB = np.array(intTestLabels)
print(y_2KB.shape)


#import keras.ops as K
import keras.backend as K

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


# building the model
# Create a MirroredStrategy.
strategy = tf.distribute.MirroredStrategy()
print('Number of devices: {}'.format(strategy.num_replicas_in_sync))

# Open a strategy scope.
with strategy.scope():
	model = Sequential()

	input_shape = (X_test_2KB.shape[1], 4)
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
	attention_layer = tf.keras.layers.MultiHeadAttention(num_heads=attenN, key_dim=256)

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
	





import h5py

print('Testing model for ...')


model_2KB_large = folder + "HMEC_E119_DNase.narrowPeak.overlapH3K27ac.merged100bp.center2KB." + attenNstr + "heads.considerRC.weights.hdf5"

model.load_weights(model_2KB_large)
tresults = model.evaluate(X_test_2KB, y_2KB, batch_size=1000)
print(tresults)
y_pred_2KB = model.predict(X_test_2KB, batch_size=1000, verbose=1)

print('Calculating AUC...')
auroc_2KB = metrics.roc_auc_score(y_2KB, y_pred_2KB)
auprc_2KB = metrics.average_precision_score(y_2KB, y_pred_2KB)
print(auroc_2KB)
print(auprc_2KB)


import matplotlib
matplotlib.get_backend()
from matplotlib import pyplot as plt
### plot ROC curve

    
fpr, tpr, threshold = metrics.roc_curve(y_2KB, y_pred_2KB)
plt.plot(fpr,tpr,lw=2,label="auROC="+str(auroc))
#print(len(fpr2), len(tpr2), len(threshold2))
    
legend = 'auROC = %0.2f' % auroc


plt.plot([0, 1], [0, 1], 'k--')
plt.xlabel('False positive rate')
plt.ylabel('True positive rate')
plt.title('ROC curve')
plt.legend([legend], loc='best')

plt.savefig("./ROC_curve_HMEC.png", dpi=300)
plt.show()
