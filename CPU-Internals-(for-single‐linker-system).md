# CPU Internals (for single-linker system)

GitHub Repository: [https://github.com/cheehongsg/CPU/](https://github.com/cheehongsg/CPU/) 

## Read Id convention

To handle billions of reads efficiently and record comprehensive information for troubleshooting, CPU encode information into the first 4 numbers of the read id. To allow existing deduplication tools to handle CPU data, CPU keep the Illumina cluster positional information ```:tile:x:y``` as-is.

For implementation details, see function ```buildReadId(...)``` in ```source/cputagcommon.h``` [line 398-411](https://github.com/cheehongsg/CPU/blob/master/source/cputagcommon.h#L398-L411).


```c {.line-numbers}
static inline void buildReadId (const cpu_record_t *pr, const cpu_fq_t *pfq, int tagFamily, uint16_t totalTags, uint16_t numTags, uint16_t tagId, const char *position, char *szBuffer)
{
	//@<#tags-in-pairs>:<pair-id>:<read1/2>:<#Tag>:<TagId>:<linkerType>:<tiedLinkertype>:<finalLinkerType>:<classification>
	// ---> transformed --->
	//@<pair-id>
	//:[5-bits as dec]total(2b),readid(1b),totalTgs(1b),tagid(1b)
	//:[16-bits as dec]tied(8b)linker(8b)
	//:[16-bits as dec]class(8b)final linker(8b)
	//:tile:x:y
	uint8_t num2 = tagFamily | (totalTags-1)<<3 | ((pfq->readId-1)<<2) | ((numTags-1)<<1) | (tagId-1);
	uint16_t num3 = pr->tied_linker_type << 8 | pr->linker_type;
	uint16_t num4 = pr->classification << 8 | pr->finalLinkerType;
	sprintf(szBuffer, "%ld:%d:%d:%d%s", pfq->pairId, num2, num3, num4, position);
}
```

### Understanding the CPU fastq records
Assume that you have a paired-end fastq generated from single-linker ChIA-PET library sequencing, (i.e. both R/1 and its mate R/2 of an insert), and processed by ```CPU stag```, you will find tags' fastq recorded generated from each read-pair.

For example, there is a total of 3 tags detected and they are recorded in the fastq output by ```CPU```. (The valid range of tags that can be generated are 0, 1, 2, 3 and 4 commonly. Although higher tag counts (>4) are possible, the downstream analysis tools do not use the information.)

```
@3:82:130:898:1319:10239:6324
@3:83:130:898:1319:10239:6324
@3:84:130:898:1319:10239:6324
```

| field | tag11 | tag12 | tag21 |
| - | - | - | - |
| pair-id | 3 | 3 | 3 |
| ***num2***<br>CPU_TAGTYPE<sup>[see&nbsp;note&nbsp;1]</sup>+[5-bits as dec]<br>total(2b),<br>readid(1b),<br>totalTgs(1b),<br>tagid(1b) | 82&nbsp;=&nbsp;1010010<sub>2</sub><br>1000000<sub>2</sub> = ```CPU_TAGTYPE_SILINKER``` (2<<5)<br>10000<sub>2</sub> = ((**totalTags**_(=3)_-1)<<3<br>000<sub>2</sub> = ((**readId**_(=1)_-1)<<2)<br>10<sub>2</sub> = ((**numTags**_(=2)_-1)<<1)<br>0<sub>2</sub> = (**tagId**_(=1)_-1) | 83&nbsp;=&nbsp;1010011<sub>2</sub><br>1000000<sub>2</sub> = ```CPU_TAGTYPE_SILINKER``` (2<<5)<br>10000<sub>2</sub> = ((**totalTags**_(=3)_-1)<<3<br>000<sub>2</sub> = ((**readId**_(=1)_-1)<<2)<br>10<sub>2</sub> = ((**numTags**_(=2)_-1)<<1)<br>1<sub>2</sub> = (**tagId**_(=2)_-1) | 84&nbsp;=&nbsp;1010100<sub>2</sub><br>1000000<sub>2</sub> = ```CPU_TAGTYPE_SILINKER``` (2<<5)<br>10000<sub>2</sub> = ((**totalTags**_(=3)_-1)<<3<br>100<sub>2</sub> = ((**readId**_(=2)_-1)<<2)<br>00<sub>2</sub> = ((**numTags**_(=1)_-1)<<1)<br>0<sub>2</sub> = (**tagId**_(=1)_-1) |
| ***num3***<br>linkers detection<br>[16-bits as dec]<br>tied<sup>[see&nbsp;note&nbsp;2]</sup>(8b)<br>linker<sup>[see&nbsp;note&nbsp;3]</sup>(8b) | 130&nbsp;=&nbsp;0x0082<br>0x00<br>0x82 | 130&nbsp;=&nbsp;0x0082<br>0x00<br>0x82 | 130&nbsp;=&nbsp;0x0082<br>0x00<br>0x82 |
| ***num4***<br>classification<br>[16-bits as dec]<br>class<sup>[see&nbsp;note&nbsp;4]</sup>(8b)<br>final&nbsp;linker<sup>[see&nbsp;note&nbsp;5]</sup>(8b) | 898&nbsp;=&nbsp;0x0382<br>0x03<br>0x82 | 898&nbsp;=&nbsp;0x0382<br>0x03<br>0x82 | 898&nbsp;=&nbsp;0x0382<br>0x03<br>0x82 |
| tile | 1319 | 1319 | 1319 |
| x | 10239 | 10239 | 10239 |
| y | 6324 | 6324 | 6324 |

#### Interpretation

These 3 tags (**totalTags**) are extracted from read-pair#3 of the original paired-end fastq file.

Specifically, single-linker (```CPU_TAGTYPE_SILINKER```) is detected in R/1 and tag11 (**&lt;readId&gt;&lt;tagId&gt;**=11) and tag12 are extracted. No linker is detected in R/2 (but we infer that the insert contains ```CPU_TAGTYPE_SILINKER``` from the mate R/1) and tag21 is extracted.


<sup>[note&nbsp;1]</sup> The ChiA-PET linker system (```CPU_TAGTYPE```) used to generate the libraries. See [```source/cputagcommon.h (line 41-44)```](https://github.com/cheehongsg/CPU/blob/master/source/cputagcommon.h#L41-L44)

```c
#define CPU_TAGTYPE_DILINKER     (0<<5)
#define CPU_TAGTYPE_LMP          (1<<5)
#define CPU_TAGTYPE_SILINKER     (2<<5)
#define CPU_TAGTYPE_EXTENDED     (7<<5)
```

<sup>[note&nbsp;2]</sup> When more than one linker is detected in the read-pair and have equally good linker alignment score, it is considered a "tied" linker. This is recorded and the information is available for downstream program to have customized processing based on their experiment setup. See <sup>[note&nbsp;3]</sup> for the value encoding.

<sup>[note&nbsp;3]</sup> The first detected linker in the read-pair.  See [```source/cpustag.h (line 23-28)```](https://github.com/cheehongsg/CPU/blob/master/source/cpustag.h#L23-L28)

```c
// assume linkerA and rcLinkerA
#define LINKER_RC_SINGLE_PRIV    0x0001
#define LINKER_SINGLE_PRIV       0x0002
#define LINKER_RC_SINGLE    (LINKER_RC_SINGLE_PRIV|LINKER_FULL)
#define LINKER_SINGLE       (LINKER_SINGLE_PRIV|LINKER_FULL)
```
This is further augmented by other information. See [```source/cpulinker.h (line 9-12)```](https://github.com/cheehongsg/CPU/blob/master/source/cpulinker.h#L9-L12)

```c
#define LINKER_PAIRED       0x0010 // paired tags
#define LINKER_TIED         0x0020 // tied linker
#define LINKER_HALF         0x0040 // a half linker
#define LINKER_FULL         0x0080 // a full linker
```

<sup>[note&nbsp;4]</sup> Classification of all the detected linker(s) in the read-pair. See [```source/cpustag.h (line 14-19)```](https://github.com/cheehongsg/CPU/blob/master/source/cpustag.h#L14-L19)

```c
//#define CPU_OUTPUT_NONE        0x0000
//#define CPU_OUTPUT_TIED        0x0001
//#define CPU_OUTPUT_CONFLICT    0x0002
#define CPU_OUTPUT_SL_2TAGS    0x0003
#define CPU_OUTPUT_SL_1TAG     0x0004
#define CPU_OUTPUT_SL_COUNT    0x0005
```

<sup>[note&nbsp;5]</sup> The final linker considered representative of the all the detected linker(s) in the read-pair. See <sup>[note&nbsp;3]</sup> for the value encoding.


## Tags alignment

The extracted tags from the read-pairs are mapped independently using bwa aln + bwa samse and bwa mem depending on the tag length. ```cpu pair``` considers the mapping results of the tags from read-pair that have been mapped independently and group the tags-pair broadly into (1) both tags originate from a unique genmoic location (label UU), (2) one of the tags from the pair-tags originates from a unique genomic location (label UxxU), (3) both tags from the pair-tags mapped to multiple genomic locations (label xx), and (4) one or both tags from the pair-tags do not map to the reference genome (label nn).

See [```source/cpupair.c (line 42-48)```](https://github.com/cheehongsg/CPU/blob/master/source/cpupair.c#L42-L48)

```c
#define CPU_PAIR_OUTPUT_UU            0
#define CPU_PAIR_OUTPUT_UxxU          1
#define CPU_PAIR_OUTPUT_xx            2
#define CPU_PAIR_OUTPUT_nn            3
#define CPU_PAIR_OUTPUT_UU_DISCORDANT 4
#define CPU_PAIR_OUTPUT_UU_FAILED     5
#define CPU_PAIR_OUTPUT_COUNT         (CPU_PAIR_OUTPUT_UU_FAILED+1)
```
