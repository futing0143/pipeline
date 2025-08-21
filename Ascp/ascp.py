import os
import argparse
import logging
import datetime
import time
import sys

d_srr = '/cluster/home/futing/pipeline/Download_ascp/ascp2.sh'
d_fq = '/cluster/home/futing/pipeline/Download_ascp/ascp.sh'

def main():
    parser = argparse.ArgumentParser()

    parser.add_argument('-d', '--dir', help='txt/SRR to download',
                        required=True)
    parser.add_argument('-s', '--speed', 
                        required=True,help='output dir')
    parser.add_argument('-l', '--log', help='log file',)
    args = parser.parse_args()

    down(args)

def down(opt):
  
    
    logging.basicConfig(level=logging.INFO,filename=opt.log,filemode='w')
    for k in opt.__dict__.keys():
        logging.debug('# ' + k + ': ' + str(opt.__dict__[k]))
    
    now = datetime.datetime.now()
    month = now.month
    day = now.day
    hour = now.hour
    minute = now.minute
    logging.info(' start Date: %s/%s, %s:%s' % (month, day,hour,minute))

    GSE = []
    for val in os.listdir(opt.dir):
        if val.endswith('.txt') and val.startswith('GSE'):
            GSE.append(val.split('.')[0])
    
    for i,val in enumerate(GSE):
        logging.info('%s||%s downloading....%s' % (i, len(GSE), val))

        if not os.path.exists(opt.dir + '/' + val):
            os.mkdir(opt.dir + '/' + val)
        
        cmd = '%s %s %s %s' % (d_fq, opt.dir + '/' + val + '.txt', opt.dir + '/' + val, opt.speed)
        print(cmd)
        os.system(cmd)



    logging.info(' end Date: %s/%s, %s:%s' % (month, day,hour,minute))
    



if __name__ == '__main__':
    Time = time.time()
    main()
    print('=============time spen ', time.time() - Time, '===================')