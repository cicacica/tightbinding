################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables 
O_SRCS += \
../matvecop.o \
../setup.o \
../tbcal.o 

C_SRCS += \
../matvecop.c \
../setup.c \
../tbcal.c 

OBJS += \
./matvecop.o \
./setup.o \
./tbcal.o 

C_DEPS += \
./matvecop.d \
./setup.d \
./tbcal.d 


# Each subdirectory must supply rules for building sources it contributes
%.o: ../%.c
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C Compiler'
	gcc -O0 -g3 -Wall -c -fmessage-length=0 -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@:%.o=%.d)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '


